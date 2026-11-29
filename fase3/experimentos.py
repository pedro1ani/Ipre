"""Una partición: oculta todas las concentraciones de su máscara antes de construir consultas."""
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from threadpoolctl import threadpool_limits

from protocolo.diseno import consultas
from .diseno import BASE, CLAVES, CONFIGS, MODELOS, SALIDA, SENS, dominio, entradas, guardar, paneles
from .modelos import (CASOS, DIM, DOM, GENERAL, NEG, OBJ, OK, PROT, VACIO, VISIBLE,
                      cadena, estimar_proteinas, limpio, regresiones, soporte, vecinos, visibles)


def enmascarar(test, q):
    v = test.loc[q.cultivo].to_numpy(copy=True)
    for i, ocultas in enumerate(q.ocultas):
        campos = ocultas.split("|")
        if q.objetivo.iat[i] not in campos:
            raise ValueError("Una máscara dejó visible su objetivo.")
        indices = test.columns.get_indexer(campos)
        if (indices < 0).any():
            raise ValueError("La máscara contiene un metabolito que no está en la matriz.")
        v[i, indices] = np.nan
    return v


def evaluar(train, p, grupos, test, ptest, q):
    catalogo = paneles(train, p, grupos)
    xt = pd.concat([train, p], axis=1)
    cols = xt.columns
    datos = xt.to_numpy()
    vm = enmascarar(test, q)
    vp = ptest.loc[q.cultivo].to_numpy()
    consulta = np.column_stack([vm, vp])
    pe, pq = estimar_proteinas(p, ptest)
    sint = pd.DataFrame(pq, index=ptest.index, columns=p.columns).loc[q.cultivo].to_numpy()
    rr = np.full((len(q), len(CLAVES)), OBJ, dtype=np.uint8)
    pp = np.full(rr.shape, np.nan)
    sd = np.full(rr.shape, np.nan)
    idx = {c: i for i, c in enumerate(CLAVES)}
    planes, dominios, pendientes = [], [], defaultdict(list)
    grupos = grupos.loc[train.index]
    g = grupos.to_numpy()

    def escribir(filas, clave, val, mot, desv=None):
        col = idx[clave]
        pp[filas, col], rr[filas, col] = val, mot
        if desv is not None:
            sd[filas, col] = desv

    indices = q.groupby("objetivo", sort=False).indices
    rangos = {}
    for y, info in catalogo.items():
        iy = cols.get_loc(y)
        eff = info["apto"]
        filas = indices.get(y, np.empty(0, dtype=int))
        yy = train[y].to_numpy()
        for config, (ms, ps) in info["panel"].items():
            planes.append(dict(objetivo=y, config=config, apto_objetivo=eff, elegible_original=info["original"],
                               metabolitos="|".join(ms), proteinas="|".join(ps), atributos_bayes="", ecuaciones_iterativo="", rondas=0,
                               alerta_convergencia=False, n_entrena=int(np.isfinite(yy).sum())))
        if not len(filas) or not eff:
            continue
        escribir(filas, BASE, SimpleImputer(strategy="median").fit(yy[:, None]).statistics_[0], GENERAL)
        for pos, config in enumerate(CONFIGS[:-1]):
            plan = planes[-7+pos]
            ms, ps = info["panel"][config]
            nm = len(ms)
            planes_y = ms+ps
            if ((config in ("M0", "M1", "M4", "M5") and not ms) or
                (config in ("M2", "M3", "M4", "M5") and not ps) or
                    (config in ("M0", "M1") and not info["original"])):
                for modelo in MODELOS:
                    rr[filas, idx[f"{config}/{modelo}"]] = VACIO
                if config in ("M4", "M5"):
                    rr[filas, idx[config+"/KNN3_sin_balance"]] = VACIO
                if config == "M5":
                    rr[filas, idx[SENS]] = VACIO
                continue
            cc = cols.get_indexer(planes_y)
            x = datos[:, cc]
            v = consulta[np.ix_(filas, cc)]
            k, km = vecinos(yy, x, v, nm)
            escribir(filas, config+"/KNN3", k, km)
            if config in ("M4", "M5"):
                ko, ro = vecinos(yy, x, v, nm, False)
                escribir(filas, config+"/KNN3_sin_balance", ko, ro)
            bay, lin, act = regresiones(yy, x, v, nm, g)
            escribir(filas, config+"/Bayes", *bay)
            escribir(filas, config+"/Lineal", *lin)
            plan["atributos_bayes"] = "|".join(planes_y[j] for j in act)
            tr = np.isfinite(x[:, nm:]).all(axis=1)
            # Todas las proteínas del panel son realmente medidas en la cadena primaria.
            pot = visibles(v, nm, len(ps))
            vp_ok = np.isfinite(v[:, nm:]).all(axis=1)
            riter = np.full(len(v), CASOS, dtype=np.uint8)
            riter[~vp_ok] = PROT
            riter[vp_ok & ~pot] = VISIBLE
            incluir = pot & vp_ok
            if soporte(yy[tr], g[tr]) and incluir.any():
                # Si una columna se queda vacía al exigir proteínas completas no puede entrar en la cadena.
                predcols = [j for j in cc if np.isfinite(datos[tr, j]).any()]
                if (not nm or any(j < train.shape[1] for j in predcols)) and len(predcols) >= 1:
                    campos = tuple(sorted([iy, *predcols]))
                    pendientes[(campos, tr.tobytes())].append(
                        (filas[incluir], iy, idx[config+"/Iterativo"], plan))
            rr[filas, idx[config+"/Iterativo"]] = riter
            if config == "M5":
                j = p.columns.get_indexer(ps)
                xx = np.column_stack((datos[:, cc[:nm]], pe[:, j]))
                vv = np.column_stack((v[:, :nm], sint[np.ix_(filas, j)]))
                bs, _, _ = regresiones(yy, xx, vv, nm, g, solo_bayes=True)
                escribir(filas, SENS, *bs)
                qprot = pd.DataFrame(v[:, nm:], columns=ps)
                gate, det = dominio(train[y], p[ps], grupos, qprot)
                for gene, lo, hi, na, nb, ef in det:
                    dominios.append((y, gene, lo, hi, na, nb, ef))
                rangos[y] = (filas, gate)
    # Compartir exactamente el mismo ajuste cuando cambian el objetivo o la máscara, pero no el panel.
    for (campos, mascara), usos in pendientes.items():
        tr = np.frombuffer(mascara, dtype=bool)
        filas = np.concatenate([u[0] for u in usos])
        v, it, aviso, ecuaciones = cadena(datos[np.ix_(tr, campos)], consulta[np.ix_(filas, campos)])
        inicio = 0
        for f, iy, k, plan in usos:
            fin = inicio+len(f)
            val = v[inicio:fin, campos.index(iy)]
            ok = limpio(val)
            pp[f, k] = np.where(ok, np.maximum(0, val), np.nan)
            rr[f, k] = np.where(ok, OK, NEG)
            plan["rondas"], plan["alerta_convergencia"] = it, aviso
            plan["ecuaciones_iterativo"] = ";".join("|".join(cols[campos[j]] for j in vecinos_ronda)
                                                    for vecinos_ronda in ecuaciones.get(campos.index(iy), []))
            inicio = fin
    for metodo in MODELOS:
        a, b = idx["M5/"+metodo], idx["M6/"+metodo]
        pp[:, b], rr[:, b], sd[:, b] = pp[:, a], rr[:, a], sd[:, a]
        for filas, gate in rangos.values():
            quitar = filas[(~gate) & np.isfinite(pp[filas, b])]
            pp[quitar, b], sd[quitar, b], rr[quitar, b] = np.nan, np.nan, DOM
    planes = pd.DataFrame(planes)
    for c in ["atributos_bayes", "ecuaciones_iterativo", "rondas", "alerta_convergencia"]:
        planes.loc[planes.config.eq("M6"), c] = planes.loc[planes.config.eq("M5"), c].to_numpy()
    return pp, rr, sd, planes, pd.DataFrame(dominios, columns=["objetivo", "proteina", "minimo", "maximo", "grupos_A", "grupos_B", "biserial"])


def particion(args):
    fold, tr, te, real = args
    with threadpool_limits(limits=1):
        m, p, meta = entradas()
        assert set(meta.loc[tr, "grupo"]).isdisjoint(meta.loc[te, "grupo"])
        train, test = m.loc[tr], m.loc[te]
        q = consultas(train, test, real=real).reset_index(drop=True)
        pp, rr, sd, planes, dom = evaluar(train, p.loc[tr], meta.grupo, test, p.loc[te], q)
        if not real:
            q["verdad"] = np.array([test.at[s, y] for s, y in zip(q.cultivo, q.objetivo)])
            assert np.isfinite(q.verdad).all()
        q["grupo"] = q.cultivo.map(meta.grupo)
        iqr = train.quantile(.75)-train.quantile(.25)
        q["IQR_train"] = q.objetivo.map(iqr)
        q["fold"] = fold
        carpeta = Path("aplicacion" if real else "particiones")/fold
        guardar(q, carpeta/"consultas.csv.gz")
        guardar(planes, carpeta/"atributos.csv.gz")
        guardar(dom, carpeta/"dominio.csv.gz")
        assert np.array_equal(np.isfinite(pp), np.isin(rr, [OK, GENERAL]))
        np.savez_compressed(SALIDA/carpeta/"pred.npz", pred=pp, motivo=rr, sd=sd, claves=np.array(CLAVES))
        return fold, len(q)
