"""Referencias independientes, auditoría de máscaras y sensibilidad de proteínas estimadas."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler

from protocolo.datos import PRIV, PUB, huella, leer_matriz
from protocolo.validar import validar
from .diseno import CLAVES, KNN_BASE, MIN_G, MIN_N, SALIDA, guardar
from .experimentos import enmascarar
from .modelos import estimar_proteinas, soporte
from .regla import leer


def control_original(ruta, splits, procesos):
    carpeta = Path(ruta).resolve() if ruta else PRIV
    if not (carpeta/"congelado.json").exists():
        if ruta:
            raise ValueError("La carpeta indicada no contiene la validación de referencia congelada.")
        validar(procesos)
    cierre = json.loads((carpeta/"congelado.json").read_text())
    diseno = json.loads((carpeta/"diseno.json").read_text())
    for nombre in ("ishii.csv", "auxiliares.csv", "mmc2.csv", "metadatos.csv", "ausencias.csv"):
        assert huella(carpeta/nombre) == cierre["entradas"][nombre] == huella(PRIV/nombre), nombre
    for nombre, h in diseno["codigo"].items():
        assert huella(PUB.parent/nombre) == h, nombre
    assert huella(carpeta/"externas.csv.gz") == cierre["externas"]
    assert huella(carpeta/"diseno.json") == cierre["diseno"]
    evidencia = []
    for fold, (tr, te) in splits.items():
        assert list(tr) == diseno["particiones"][fold]["train"] and list(
            te) == diseno["particiones"][fold]["test"]
        origen = carpeta/"particiones"/fold
        ref = pd.read_csv(origen/"consultas.csv")
        q, pp, _, _ = leer(fold)
        pd.testing.assert_frame_equal(q[ref.columns], ref, check_dtype=False)
        assert huella(origen/"consultas.csv") == cierre["mascaras"][fold]
        assert huella(origen/"pred.csv.gz") == json.loads((origen/"ok.json").read_text())["pred"]
        base = pd.read_csv(origen/"pred.csv.gz", float_precision="round_trip")
        base = base.query("opcion=='A_amplio' and metodo=='KNN3'").set_index("evento").reindex(q.evento)
        v = pp[:, CLAVES.index(KNN_BASE)]
        np.testing.assert_allclose(v, base.pred, rtol=1e-11, atol=1e-12, equal_nan=True)
        evidencia.append(dict(fold=fold, eventos=len(q), predicciones_KNN=np.isfinite(v).sum(),
                              diferencia_maxima_mM=np.nanmax(abs(v-base.pred)), sha_mascara_referencia=huella(origen/"consultas.csv")))
    guardar(pd.DataFrame(evidencia), "reproduccion_control.csv")
    orig = pd.read_csv(carpeta/"externas.csv.gz", float_precision="round_trip")
    return orig


def sensibilidad_proteinas(m, p, meta, externas):
    """Verdades proteicas originales, distintas de las verdades metabólicas de la comparación principal."""
    filas = []
    for fold, (tr, te) in externas.items():
        train = p.loc[tr]
        for j, gene in enumerate(p):
            if not soporte(train[gene].to_numpy(), meta.loc[tr, "grupo"].to_numpy()):
                continue
            q = p.loc[te].copy()
            verdad = q[gene].to_numpy(copy=True)
            q[gene] = np.nan
            _, estim = estimar_proteinas(train, q)
            med = train[gene].median()
            filas.extend((fold, s, gene, real, estim[i, j], med)
                         for i, (s, real) in enumerate(zip(te, verdad)) if np.isfinite(real))
    tab = pd.DataFrame(filas, columns=["fold", "cultivo", "proteina",
                       "verdad_mg_g", "KNN3_mg_g", "mediana_mg_g"])
    guardar(tab, "sensibilidad_proteinas_ocultas.csv.gz")
    ger = leer_matriz("mmc2")
    filas = []
    for s in ger.index:
        for y in ger:
            n = ger.drop(s)[y].count()
            filas.append((s, y, n, len(ger)-1, False,
                         "entrenamiento_separado_menor_que_10;sin_proteinas_absolutas"))
    guardar(pd.DataFrame(filas, columns=["condicion_apartada", "objetivo", "medidos_entrenamiento",
                                         "condiciones_entrenamiento", "modelo_admisible", "motivo"]),
            "gerosa_entrenamiento_separado.csv")


def aporte_distancia(m, p, meta, externas):
    """Fracción de la suma de cuadrados atribuible a proteínas en los tres vecinos elegidos."""
    filas = []
    for fold, (tr, te) in externas.items():
        plan = pd.read_csv(SALIDA/"particiones"/fold/"atributos.csv.gz", keep_default_na=False)
        q, _, _, _ = leer(fold)
        todo = pd.concat([m, p], axis=1)
        v = np.column_stack((enmascarar(m.loc[te], q), p.loc[q.cultivo].to_numpy()))
        train = todo.loc[tr].to_numpy()
        for (y, config), sub in plan[plan.config.isin(["M4", "M5"])].groupby(["objetivo", "config"]):
            a = sub.iloc[0]
            ix = np.flatnonzero(q.objetivo.eq(y))
            if not len(ix) or not (a.apto_objetivo and a.proteinas and a.metabolitos):
                continue
            ms, ps = a.metabolitos.split("|"), a.proteinas.split("|")
            campos = todo.columns.get_indexer(ms+ps)
            nm, np_ = len(ms), len(ps)
            sc = StandardScaler().fit(train[:, campos])
            z = sc.transform(train[:, campos])
            qq = sc.transform(v[np.ix_(ix, campos)])
            dif = (qq[:, None, :]-z[None, :, :])**2
            cm, cp = np.isfinite(dif[:, :, :nm]).sum(axis=2), np.isfinite(dif[:, :, nm:]).sum(axis=2)
            dm, dp = np.nansum(dif[:, :, :nm], axis=2), np.nansum(dif[:, :, nm:], axis=2)
            don = (cm > 0) & (cp > 0) & np.isfinite(m.loc[tr, y].to_numpy())[None, :]
            for nombre, sm, sp in [("agrupada", dm/nm, dp/np_), ("sin_balance", dm, dp)]:
                dist = np.where(don, (sm+sp)/np.maximum(1, cm+cp), np.inf)
                j = np.argpartition(dist, 2, axis=1)[:, :3]
                with np.errstate(invalid="ignore", divide="ignore"):
                    frac = np.take_along_axis(sp/(sm+sp), j, axis=1)
                valid = (don.sum(axis=1) >= 3)[:, None] & np.isfinite(frac)
                if valid.any():
                    filas.append((fold, y, config, nombre, nm, np_, valid.sum(), frac[valid].mean()))
    guardar(pd.DataFrame(filas, columns=["fold", "objetivo", "config", "distancia", "n_metabolitos", "n_proteinas",
                                         "vecinos_medibles", "fraccion_proteinas_distancia2"]), "balance_KNN.csv")
