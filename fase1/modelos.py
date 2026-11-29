"""Predicción de cada objetivo con su panel. Las verdades se incorporan al puntuar."""
from collections import defaultdict
import json

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import BayesianRidge
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from protocolo.datos import PRIV, leer_matriz
from protocolo.modelos import estimar, iterador, matriz_consultas

from .asociaciones import SALIDA
from .atributos import ESTRATEGIAS, METODOS, relaciones, seleccionar


def ridge_directa(train, consulta):
    """Una regresión por objetivo. Los blancos de X se reemplazan por la mediana del ajuste."""
    donan = train[np.isfinite(train[:, 0])]
    x = donan[:, 1:]
    util = np.array([len(np.unique(col[np.isfinite(col)])) >= 2 for col in x.T])
    n = len(consulta)
    salida, sd = np.full(n, np.nan), np.full(n, np.nan)
    soporte = np.isfinite(consulta[:, 1:][:, util]).sum(axis=1)
    ok = soporte >= 2
    if not ok.any():
        return salida, sd, soporte
    mediana = SimpleImputer(strategy="median").fit(x[:, util])
    xx = mediana.transform(x[:, util])
    escala = StandardScaler().fit(xx)
    modelo = BayesianRidge().fit(escala.transform(xx), donan[:, 0])
    query = mediana.transform(consulta[ok, 1:][:, util])
    media, desv = modelo.predict(escala.transform(query), return_std=True)
    salida[ok] = np.maximum(0, media)
    sd[ok] = desv  # Desviación condicional del modelo sin truncar; no es un intervalo calibrado.
    return salida, sd, soporte


def evaluar(train, prueba, grupos, q, fold):
    rel = relaciones(train, grupos)
    eventos = {y: g for y, g in q.groupby("objetivo", sort=False)}
    orden = {c: i for i, c in enumerate(train)}
    planes, conjuntos = [], defaultdict(list)
    predicciones = []

    def registrar(g, y, reglas, metodo, pred, motivo, n, sd=np.nan, rondas=0, alerta=False):
        for regla in reglas:
            predicciones.append(pd.DataFrame(dict(evento=g.evento.to_numpy(), objetivo=y, estrategia=regla,
                metodo=metodo, pred=pred, motivo=motivo, n_atributos=n, sd_Bayes_mM=sd,
                rondas=rondas, alerta_convergencia=alerta)))

    for y in train:
        paneles = seleccionar(rel, y)
        mismo_panel = defaultdict(list)
        for regla in ESTRATEGIAS:
            cols = paneles[regla]
            planes.append(dict(fold=fold, objetivo=y, estrategia=regla, objetivo_elegible=y in rel.elegibles,
                atributos="|".join(cols), disponibles="|".join(c for c in rel.elegibles if c != y),
                n_atributos=len(cols), n_elegibles=len(rel.elegibles) - int(y in rel.elegibles),
                n_y=int(train[y].count()), n_grupos_y=grupos.loc[train[y].dropna().index].nunique()))
            mismo_panel[tuple(sorted(cols, key=orden.get))].append(regla)
        if y not in eventos:
            continue
        g = eventos[y]
        for cols, reglas in mismo_panel.items():
            if len(cols) < 2:
                for metodo in METODOS:
                    registrar(g, y, reglas, metodo, np.nan,
                              "objetivo_no_elegible" if y not in rel.elegibles else "panel_con_menos_de_2", len(cols))
                continue
            campos = [y, *cols]
            v = matriz_consultas(prueba, g, campos)
            valores = train[campos].to_numpy()
            fit = estimar(valores, v, len(campos), metodos=("KNN3", "KNN5"))
            for m, (p, motivo, *_) in fit.items():
                registrar(g, y, reglas, m, p, motivo, len(cols))
            p, sd, soporte = ridge_directa(valores, v)
            registrar(g, y, reglas, "BayesianRidge", p, np.where(soporte >= 2, "regresion_directa",
                      "menos_de_2_acompanantes_activos"), len(cols), sd=sd)
            # Un mismo conjunto ordenado de columnas define una sola cadena multivariada.
            # S0 requiere un único ajuste por partición, incluso con 135 objetivos.
            canon = tuple(sorted(campos, key=orden.get))
            vcanon = v[:, [campos.index(c) for c in canon]]
            conjuntos[canon].append((y, g, reglas, vcanon, np.isfinite(v[:, 1:]).sum(axis=1) >= 2))
    for canon, usos in conjuntos.items():
        escala = StandardScaler().fit(train[list(canon)].to_numpy())
        z = escala.transform(train[list(canon)].to_numpy())
        viables = [v[ok] for _, _, _, v, ok in usos if ok.any()]
        resultado = None
        rondas, alerta = 0, False
        if viables:
            modelo, alerta = iterador(z, escala)
            rondas = modelo.n_iter_
            resultado = escala.inverse_transform(modelo.transform(escala.transform(np.vstack(viables))))
        inicio = 0
        for y, g, reglas, _, ok in usos:
            p = np.full(len(g), np.nan)
            fin = inicio + ok.sum()
            if fin > inicio:
                p[ok] = resultado[inicio:fin, canon.index(y)]
            inicio = fin
            motivo = np.where(ok, "modelo_con_acompanantes", "menos_de_2_acompanantes").astype(object)
            mala = p < -1e-12
            p[mala], motivo[mala] = np.nan, "resultado_negativo"
            registrar(g, y, reglas, "Iterativo", np.maximum(0, p), motivo, len(canon)-1, rondas=rondas, alerta=alerta)
    return pd.concat(predicciones, ignore_index=True), pd.DataFrame(planes)


def ejecutar_particion(tarea):
    fold, train_ids, test_ids = tarea
    ish, meta = leer_matriz("ishii"), leer_matriz("metadatos")
    q = pd.read_csv(PRIV / "particiones" / fold / "consultas.csv")
    assert set(meta.loc[train_ids, "grupo"]).isdisjoint(meta.loc[test_ids, "grupo"])
    assert set(q.cultivo) <= set(test_ids)
    with threadpool_limits(limits=1):
        p, a = evaluar(ish.loc[train_ids], ish.loc[test_ids], meta.grupo, q, fold)
    assert not p.duplicated(["evento", "estrategia", "metodo"]).any()
    assert len(p) == len(q) * len(ESTRATEGIAS) * len(METODOS)
    dest = SALIDA / "particiones" / fold
    dest.mkdir(parents=True, exist_ok=True)
    p.to_csv(dest / "pred.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    a.to_csv(dest / "atributos.csv", index=False)
    return fold
