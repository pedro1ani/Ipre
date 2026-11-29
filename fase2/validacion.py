"""Pruebas externas sobre cultivos excluidos. El modelo nunca recibe el objetivo de prueba."""
import warnings

import numpy as np
import pandas as pd

from protocolo.diseno import consultas, elegibilidad, escoger_companeros
from protocolo.modelos import estimar
from protocolo.validar import particiones
from .datos import MIN_GRUPOS, MIN_PARES, SALIDA, guardar


def rectas(x, y, grupos, consulta, log=False):
    """Ajusta cada pareja en sus casos completos. El mismo entrenamiento define la mediana."""
    pares = np.isfinite(x[:, :, None]) & np.isfinite(y[:, None, :])
    n = pares.sum(axis=0)
    ng = sum(pares[grupos == g].any(axis=0).astype(int) for g in np.unique(grupos))
    permitir = (n >= MIN_PARES) & (ng >= MIN_GRUPOS)
    if log:
        permitir &= ~((pares & ((x[:, :, None] <= 0) | (y[:, None, :] <= 0))).any(axis=0))
        with np.errstate(divide="ignore", invalid="ignore"):
            x, y, consulta = (np.where(z > 0, np.log(z), np.nan) for z in (x, y, consulta))
    a = np.where(pares, x[:, :, None], 0.)
    b = np.where(pares, y[:, None, :], 0.)
    mx, my = a.sum(axis=0)/np.maximum(n, 1), b.sum(axis=0)/np.maximum(n, 1)
    ac, bc = np.where(pares, a-mx, 0.), np.where(pares, b-my, 0.)
    sxx, syy = (ac*ac).sum(axis=0), (bc*bc).sum(axis=0)
    # La condición de variación se verifica en unidades originales o log según el ajuste.
    with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        warnings.simplefilter("ignore", RuntimeWarning)
        rangox = np.nanmax(np.where(pares, x[:, :, None], np.nan), axis=0) - \
            np.nanmin(np.where(pares, x[:, :, None], np.nan), axis=0)
        rangoy = np.nanmax(np.where(pares, y[:, None, :], np.nan), axis=0) - \
            np.nanmin(np.where(pares, y[:, None, :], np.nan), axis=0)
        valido = permitir & (sxx > 0) & (syy > 0) & (rangox > 0) & (rangoy > 0)
        b1 = np.where(valido, (ac*bc).sum(axis=0)/sxx, np.nan)
        pred = my+(consulta[:, :, None]-mx)*b1
        if log:
            pred = np.exp(pred)
        mediana = np.nanmedian(np.where(pares, b, np.nan), axis=0)
    pred[(pred < 0) | ~np.isfinite(pred)] = np.nan
    return pred, mediana, valido


def knn_metabolitos(met, tr, te, meta):
    train, prueba = met.loc[tr], met.loc[te]
    eg = elegibilidad(train, meta.grupo)
    cols = eg.index[eg.elegible]
    out = np.full((len(te), len(met.columns)), np.nan)
    for i, y in enumerate(met):
        if y not in cols:
            continue
        atributos = escoger_companeros(train, cols, y)
        if len(atributos) < 2:
            continue
        campos = [y, *atributos]
        v = prueba[campos].to_numpy(copy=True)
        v[:, 0] = np.nan
        out[:, i] = estimar(train[campos].to_numpy(), v, len(campos), ("KNN3",))["KNN3"][0]
    return out


def evaluar_pares(met, prot, meta):
    pst, mst = prot.to_numpy(), met.to_numpy()
    _, externas = particiones(met, meta)
    forma = (2, len(met), len(prot.columns), len(met.columns))
    pred, log, base = (np.full(forma, np.nan) for _ in range(3))
    knn = np.full((2, len(met), len(met.columns)), np.nan)
    fold = np.full((2, len(met)), "", dtype="U5")
    intentos, ajustes = [], []
    for nombre, (tr, te) in externas.items():
        fam = int(nombre.startswith("S"))
        a, b = met.index.get_indexer(tr), met.index.get_indexer(te)
        assert not set(meta.loc[tr, "grupo"]) & set(meta.loc[te, "grupo"])
        fold[fam, b] = nombre
        q = consultas(met.loc[tr], met.loc[te])
        indiv = q[q.tipo.eq("individual")]
        medidas = met.loc[te].notna()
        assert set(zip(indiv.cultivo, indiv.objetivo)) == set(medidas.stack()[lambda v:v].index)
        intentos.append(indiv.assign(fold=nombre))
        r, m, v = rectas(pst[a], mst[a], meta.grupo.to_numpy()[a], pst[b])
        l, _, vl = rectas(pst[a], mst[a], meta.grupo.to_numpy()[a], pst[b], True)
        obs = np.isfinite(mst[b])[:, None, :]
        pred[fam, b] = np.where(obs, r, np.nan)
        log[fam, b] = np.where(obs, l, np.nan)
        base[fam, b] = np.where(obs & np.isfinite(pst[b, :, None]) & v, m[None, :, :], np.nan)
        knn[fam, b] = np.where(obs[:, 0, :], knn_metabolitos(met, tr, te, meta), np.nan)
        for j, g in enumerate(prot):
            for k, y in enumerate(met):
                ajustes.append((nombre, y, g, bool(v[j, k]), bool(vl[j, k])))
    assert (fold != "").all()
    guardar(pd.concat(intentos, ignore_index=True), "mascaras_individuales.csv.gz")
    guardar(pd.DataFrame(ajustes, columns=["fold", "objetivo", "proteina", "recta_entrenable", "log_entrenable"]),
            "entrenabilidad_por_bloque.csv.gz")
    np.savez_compressed(SALIDA/"predicciones_externas.npz", transformaciones=np.array(["perturbacion", "serie"]),
                        cultivos=np.asarray(met.index, dtype=str), objetivos=np.asarray(met.columns, dtype=str), proteinas=np.asarray(prot.columns, dtype=str),
                        verdad=mst, recta_mM=pred, log_reexpresado_mM=log, mediana_pares=base, KNN3_metabolitos=knn, bloque=fold)
    return pred, log, base, knn, fold


def medias(error, mascara):
    return np.divide(np.where(mascara, error, 0).sum(axis=0), mascara.sum(axis=0),
                     out=np.full(mascara.shape[1:], np.nan), where=mascara.sum(axis=0) > 0)


def resumir_pares(met, prot, meta, archivos):
    pred, log, mediana, knn, fold = archivos
    y = met.to_numpy()[:, None, :]
    grupos = meta.grupo.to_numpy()
    filas = []
    for i, tipo in enumerate(("perturbacion", "serie")):
        for escala, pp, otro in [("mM", pred[i], log[i]), ("log_log", log[i], pred[i])]:
            e = pp-y
            ok = np.isfinite(e)
            comun = ok & np.isfinite(mediana[i])
            ref_knn = knn[i][:, None, :]
            ck = ok & np.isfinite(ref_knn)
            ce = ok & np.isfinite(otro)
            delta = np.abs(e)-np.abs(mediana[i]-y)
            grupos_d = np.stack([medias(delta, comun & (grupos == g)[:, None, None])
                                for g in sorted(set(grupos))])
            bloques = np.stack([medias(delta, comun & (fold[i] == g)[:, None, None])
                               for g in sorted(set(fold[i]))])
            indices = pd.MultiIndex.from_product([prot.columns, met.columns], names=["proteina", "objetivo"])
            data = dict(n=ok.sum(axis=0), intentos=np.broadcast_to(np.isfinite(y).sum(axis=0), ok.shape[1:]),
                        grupos=np.isfinite(grupos_d).sum(axis=0), bloques=np.isfinite(bloques).sum(axis=0),
                        n_comunes_mediana=comun.sum(axis=0), MAE_mM=medias(abs(e), ok), RMSE_mM=np.sqrt(medias(e*e, ok)),
                        sesgo_mM=medias(e, ok), MAE_mediana_mM=medias(abs(mediana[i]-y), comun), delta_MAE_mediana=medias(delta, comun),
                        grupos_mejora_mediana=(grupos_d < 0).sum(axis=0), bloques_mejora_mediana=(bloques < 0).sum(axis=0),
                        n_comunes_KNN=ck.sum(axis=0), MAE_en_comunes_KNN=medias(abs(e), ck), MAE_KNN_en_comunes=medias(abs(ref_knn-y), ck),
                        n_comunes_escalas=ce.sum(axis=0), MAE_escala_en_comunes=medias(abs(e), ce),
                        MAE_otra_escala_en_comunes=medias(abs(otro-y), ce))
            t = pd.DataFrame({c: a.ravel() for c, a in data.items()}, index=indices).reset_index()
            filas.append(t.assign(validacion=tipo, escala=escala, cobertura=t.n/t.intentos))
    tabla = pd.concat(filas, ignore_index=True)
    guardar(tabla, "regression_validation.csv")
    return tabla
