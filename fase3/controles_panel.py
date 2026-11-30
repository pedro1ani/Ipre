"""Dos controles externos: igual disponibilidad de tres predictores e iguales cultivos con proteínas."""
import hashlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .diseno import CLAVES, MIN_N, MODELOS, SALIDA, SEMILLA, entradas, guardar
from .experimentos import enmascarar
from .metricas import prueba_pareada
from .modelos import cadena, limpio, regresiones, soporte, vecinos, visibles
from .regla import leer

REPETICIONES = 40


def paneles_aleatorios(pares, elegidos, rng):
    """Cada sorteo reproduce exactamente los tres conteos de pares con el objetivo."""
    cantidades = pares.loc[elegidos].value_counts().sort_index()
    bancos = {n: sorted(pares[pares.eq(n)].index) for n in cantidades.index}
    return [tuple(sorted(c for n, k in cantidades.items()
                         for c in rng.choice(bancos[n], size=k, replace=False)))
            for _ in range(REPETICIONES)]


def modelo_pareado(y, x, v, nm, grupos):
    """Los dos brazos reciben las mismas filas; ninguna proteína se imputa para esta comparación."""
    n = len(v)
    salidas = {m: np.full(n, np.nan) for m in MODELOS}
    if not soporte(y, grupos):
        return salidas
    salidas["KNN3"] = vecinos(y, x, v, nm)[0]
    b, l, _ = regresiones(y, x, v, nm, grupos)
    salidas["Bayes"], salidas["Lineal"] = b[0], l[0]
    activas = np.isfinite(x).any(axis=0)
    usar = visibles(v, nm, x.shape[1] - nm)
    if usar.any() and activas[:nm].any():
        # Misma identidad y orden de columnas para los dos ajustes, con el objetivo oculto.
        a = np.column_stack([y, x[:, activas]])
        h = np.column_stack([np.full(usar.sum(), np.nan), v[usar][:, activas]])
        pred = cadena(a, h)[0][:, 0]
        salidas["Iterativo"][usar] = np.where(limpio(pred), np.maximum(0, pred), np.nan)
    return salidas


def control_fold(tarea):
    k, tr = tarea
    m, p, meta = entradas()
    train = m.loc[tr]
    q, pred, _, _ = leer(k)
    plan = pd.read_csv(SALIDA/"particiones"/k/"atributos.csv.gz", keep_default_na=False)
    plan = plan.set_index(["objetivo", "config"])
    assert set(tr).isdisjoint(q.cultivo)
    xq = pd.DataFrame(enmascarar(m, q), columns=m.columns)
    iguales, seleccion = [], []
    for y, ix in q.groupby("objetivo", sort=False).indices.items():
        a = plan.loc[(y, "M1")]
        if not (a.apto_objetivo and a.elegible_original and a.metabolitos):
            continue
        ms = a.metabolitos.split("|")
        yy = train[y].to_numpy()
        ind = ix  # enmascarar() ya ocultó también los acompañantes del patrón real
        if len(ms) == 3 and len(ind):
            pool = plan.loc[(y, "M0"), "metabolitos"].split("|")
            pares = train.loc[train[y].notna(), pool].count()
            seed = hashlib.sha256(f"{SEMILLA}|{k}|{y}".encode()).digest()[:8]
            draws = paneles_aleatorios(pares, ms, np.random.default_rng(int.from_bytes(seed, "big")))
            med = pred[ind, CLAVES.index("M1/KNN3")]
            np.testing.assert_allclose(med, vecinos(yy, train[ms].to_numpy(), xq.iloc[ind][ms].to_numpy(), 3)[0],
                                       rtol=1e-9, atol=1e-11, equal_nan=True)
            elegido = tuple(sorted(ms))
            sims = {panel: med if panel == elegido else vecinos(
                yy, train[list(panel)].to_numpy(), xq.iloc[ind][list(panel)].to_numpy(), 3)[0] for panel in set(draws)}
            valores = np.stack([sims[d] for d in draws])
            verdades = q.verdad.to_numpy()[ind]
            n = np.isfinite(valores).sum(axis=0)
            divisor = np.where(n > 0, n, np.nan)
            error = np.nansum(abs(valores - verdades), axis=0) / divisor
            sesgo = np.nansum(valores - verdades, axis=0) / divisor
            seleccion.append(q.iloc[ind][["cultivo", "objetivo", "grupo", "fold", "evento", "tipo", "verdad", "perfil"]].assign(
                seleccion_mM=med, err_spearman=abs(med - verdades), sesgo_control=sesgo, err_control=error, n_controles=n,
                paneles_distintos=len(sims), fraccion_panel_identico=draws.count(elegido)/REPETICIONES))
        proteinas = plan.loc[(y, "M5"), "proteinas"]
        if not proteinas:
            continue
        ps = proteinas.split("|")
        tr_ok = p.loc[tr, ps].notna().all(axis=1).to_numpy()
        medidas = p.loc[q.cultivo.iloc[ix], ps].to_numpy()
        te_ok = np.isfinite(medidas).all(axis=1)
        g = meta.loc[tr, "grupo"].to_numpy()[tr_ok]
        x = train[ms].to_numpy()[tr_ok]
        v = xq.iloc[ix][ms].to_numpy()[te_ok]
        base = modelo_pareado(yy[tr_ok], x, v, len(ms), g)
        mixto = modelo_pareado(yy[tr_ok], np.column_stack([x, p.loc[tr, ps].to_numpy()[tr_ok]]),
                               np.column_stack([v, medidas[te_ok]]), len(ms), g)
        for metodo in MODELOS:
            z = q.iloc[ix][["fold", "evento", "tipo", "cultivo", "grupo", "objetivo", "perfil", "verdad"]].copy()
            z["metodo"] = metodo
            z["filas_con_objetivo_original"] = np.isfinite(yy).sum()
            usadas = tr_ok & np.isfinite(yy)
            if metodo == "Lineal":
                usadas &= train[ms].notna().all(axis=1).to_numpy()
            z["filas_con_objetivo_compartidas"] = usadas.sum()
            z["cultivos_compartidos"] = "|".join(train.index[usadas])
            z["proteinas_medidas_consulta"] = te_ok
            z["base_mismas_filas"] = np.nan
            z["mixto_mismas_filas"] = np.nan
            z.loc[te_ok, "base_mismas_filas"] = base[metodo]
            z.loc[te_ok, "mixto_mismas_filas"] = mixto[metodo]
            z["base_sin_restriccion"] = pred[ix, CLAVES.index("M1/"+metodo)]
            iguales.append(z)
    return pd.concat(seleccion), pd.concat(iguales)


def resumir_azar(tabla):
    idx = ["cultivo", "objetivo", "grupo"]
    tabla = tabla[tabla.tipo.eq("individual")]
    a, b = [z.set_index(idx).sort_index() for _, z in tabla.groupby(tabla.fold.str[0])]
    # Algunas particiones no tienen tres predictores. Conservar la unión para auditar cobertura.
    w = a.add_suffix("_E").join(b.add_suffix("_S"), how="outer").reset_index()
    filas = []
    for minimo in (32, REPETICIONES):
        for objetivo, z in [("Todos", w), *w.groupby("objetivo")]:
            z = z.copy()
            for d in ("E", "S"):
                z.loc[z["n_controles_"+d].fillna(0).lt(minimo), "err_control_"+d] = np.nan
            cols = ["err_"+m+"_"+d for m in ("control", "spearman") for d in ("E", "S")]
            comunes = z.dropna(subset=cols)
            g = comunes.groupby("grupo")[cols].mean()
            fila = dict(objetivo=objetivo, controles_exigidos=minimo, n=len(comunes), grupos=len(g))
            ps = []
            for d in ("E", "S"):
                ref, sel = "err_control_"+d, "err_spearman_"+d
                dif = g[ref]-g[sel]
                p, lo, hi = prueba_pareada(dif) if len(comunes) >= MIN_N else (np.nan,)*3
                fila.update({f"MAE_Spearman_{d}": g[sel].mean(), f"MAE_control_{d}": g[ref].mean(),
                             f"ganancia_{d}": dif.mean(), f"ICinf_{d}": lo, f"ICsup_{d}": hi,
                             f"solo_spearman_{d}": (z[sel].notna() & z[ref].isna()).sum(),
                             f"solo_control_{d}": (z[sel].isna() & z[ref].notna()).sum()})
                ps.append(p)
            fila["p_ambas"] = max(ps) if np.isfinite(ps).all() else np.nan
            filas.append(fila)
    t = pd.DataFrame(filas)
    t["q_BH"] = np.nan
    for _, ids in t[t.objetivo.ne("Todos") & t.p_ambas.notna()].groupby("controles_exigidos").groups.items():
        t.loc[ids, "q_BH"] = false_discovery_control(t.loc[ids, "p_ambas"].to_numpy())
    return t


def controles_panel(folds, procesos):
    with ProcessPoolExecutor(procesos) as pool:
        resultados = list(pool.map(control_fold, [(k, tr) for k, (tr, _) in folds.items()]))
    azar, mismas = (pd.concat(tablas, ignore_index=True) for tablas in zip(*resultados))
    guardar(azar, "control_tamano_eventos.csv.gz")
    t = resumir_azar(azar)
    guardar(t[t.objetivo.eq("Todos")], "control_tamano_global.csv")
    guardar(t[t.objetivo.ne("Todos")], "control_tamano_metabolito.csv")
    guardar(mismas, "control_proteinas_mismos_cultivos.csv.gz")
    return azar, mismas
