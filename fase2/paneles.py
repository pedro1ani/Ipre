"""Prueba de una a tres proteínas y del aporte de una proteína al mismo modelo metabólico."""
import numpy as np
import pandas as pd

from protocolo.diseno import elegibilidad, escoger_companeros
from protocolo.validar import particiones
from .datos import MIN_GRUPOS, MIN_PARES, guardar

MODELOS = {"OLS1": (1, 0), "OLS3": (3, 0), "Ridge3_a1": (3, 1), "Ridge3_a10": (3, 10)}


def predecir(x, y, grupos, consulta, alpha=0):
    """Los coeficientes y la estandarización se estiman sobre los mismos casos completos."""
    ok = np.isfinite(y) & np.isfinite(x).all(axis=1)
    v = np.isfinite(consulta).all(axis=1)
    out = np.full(len(consulta), np.nan)
    if ok.sum() < MIN_PARES or len(set(grupos[ok])) < MIN_GRUPOS or not v.any():
        return out
    xs, ys = x[ok], y[ok]
    mu, sd = xs.mean(axis=0), xs.std(axis=0)
    if (sd == 0).any() or np.ptp(ys) == 0:
        return out
    z = (xs-mu)/sd
    if alpha:
        b = np.linalg.solve(z.T@z+alpha*np.eye(z.shape[1]), z.T@(ys-ys.mean()))
    elif np.linalg.matrix_rank(z) == z.shape[1]:
        b = np.linalg.lstsq(z, ys-ys.mean(), rcond=None)[0]
    else:
        return out
    out[v] = ys.mean()+(consulta[v]-mu)/sd@b
    out[(out < 0) | ~np.isfinite(out)] = np.nan
    return out


def ajustar_paneles(m, p, g, cq, mq=None):
    """Solo los índices de cq/mq identifican consultas; la verdad externa no entra al ajuste."""
    sk = pd.concat([p.add_prefix("P:"), m.add_prefix("M:")], axis=1).corr(
        method="spearman", min_periods=MIN_PARES)
    rx = sk.iloc[:p.shape[1], p.shape[1]:].to_numpy()
    xp, yy = p.to_numpy(), m.to_numpy()
    gr = g.loc[m.index].to_numpy()
    pares = np.isfinite(xp[:, :, None]) & np.isfinite(yy[:, None, :])
    ng = sum(pares[gr == k].any(axis=0).astype(int) for k in set(gr))
    puntajes = np.abs(rx)*pares.sum(axis=0)/np.maximum(1, np.isfinite(yy).sum(axis=0))
    puntajes[ng < MIN_GRUPOS] = np.nan
    pp = cq.to_numpy()
    est = {c: np.full((len(cq), len(m.columns)), np.nan) for c in [*MODELOS, "mediana"]}
    if mq is not None:
        est.update({c: np.full_like(est["mediana"], np.nan) for c in ("Ridge_3met", "Ridge_3met_1prot")})
        elig = elegibilidad(m, g)
        elig = elig.index[elig.elegible]
    paneles = []
    for k, y in enumerate(m):
        ix = sorted(np.where(np.isfinite(puntajes[:, k]))[0],
                    key=lambda i: (-puntajes[i, k], p.columns[i]))[:3]
        uny = yy[:, k]
        if np.isfinite(uny).sum() >= MIN_PARES and len(set(gr[np.isfinite(uny)])) >= MIN_GRUPOS:
            est["mediana"][:, k] = np.nanmedian(uny)
        for nombre, (cantidad, alpha) in MODELOS.items():
            if len(ix) < cantidad:
                continue
            j = ix[:cantidad]
            est[nombre][:, k] = predecir(xp[:, j], uny, gr, pp[:, j], alpha)
        mets = []
        if mq is not None and ix and y in elig:
            mets = escoger_companeros(m, elig, y)
            if len(mets) == 3:
                z = m[mets].to_numpy()
                v = mq[mets].to_numpy()
                a, b = xp[:, ix[0]], pp[:, ix[0]]
                # Comparación incremental: mismos cultivos, misma escala y penalización en ambos ajustes.
                tr, te = np.isfinite(a), np.isfinite(b)
                est["Ridge_3met"][:, k] = predecir(
                    z[tr], uny[tr], gr[tr], np.where(te[:, None], v, np.nan), 1)
                est["Ridge_3met_1prot"][:, k] = predecir(np.column_stack((z[tr], a[tr])), uny[tr], gr[tr],
                                                         np.column_stack((v, b)), 1)
        paneles.append(dict(objetivo=y, proteinas="|".join(p.columns[ix]), metabolitos="|".join(mets)))
    return est, paneles


def elegir(evaluaciones, k):
    """Filtro de soporte y comparación por grupo en intersección común de predicciones internas."""
    y = np.concatenate([v[0][:, k] for v in evaluaciones])
    grupos = np.concatenate([v[1] for v in evaluaciones])
    fold = np.concatenate([np.repeat(i, len(v[1])) for i, v in enumerate(evaluaciones)])
    pr = {c: np.concatenate([v[2][c][:, k] for v in evaluaciones]) for c in [*MODELOS, "mediana"]}
    base = np.isfinite(y) & np.isfinite(pr["mediana"])
    cobertura = {c: (base & np.isfinite(pr[c])).sum() for c in MODELOS}
    max_cobertura = max(cobertura.values())
    candidatos = [c for c, n in cobertura.items() if n >= max(MIN_PARES, .8*max_cobertura)]
    comun = base.copy()
    for c in candidatos:
        comun &= np.isfinite(pr[c])
    if not candidatos or comun.sum() < MIN_PARES or len(set(grupos[comun])) < MIN_GRUPOS or len(set(fold[comun])) < 2:
        return "mediana", int(comun.sum()), "soporte_interno_insuficiente"

    def error(c):
        d = np.abs(pr[c][comun]-y[comun])
        return np.mean([d[grupos[comun] == g].mean() for g in np.unique(grupos[comun])])
    ganador = min(["mediana", *candidatos], key=error)
    return ganador, int(comun.sum()), "menor_MAE_medio_por_grupo"


def validar_paneles(met, prot, meta):
    splits, ext = particiones(met, meta)
    gr = meta.grupo
    sal, elecciones, ajustes = [], [], []
    for nombre in [*ext, "F"]:
        interiores = []
        for i in range(3):
            clave = f"{nombre}_i{i}"
            tr, te = splits[clave]
            est, regs = ajustar_paneles(met.loc[tr], prot.loc[tr], gr, prot.loc[te])
            ajustes.extend(dict(fold=clave, **r) for r in regs)
            interiores.append((met.loc[te].to_numpy(), gr.loc[te].to_numpy(), est))
        tr, te = ext[nombre] if nombre != "F" else (met.index, met.index[:0])
        est, regs = ajustar_paneles(met.loc[tr], prot.loc[tr], gr, prot.loc[te], met.loc[te])
        ajustes.extend(dict(fold=nombre, **r) for r in regs)
        for k, y in enumerate(met):
            modelo, n, razon = elegir(interiores, k)
            elecciones.append(dict(fold=nombre, modelo=modelo,
                              n_comunes_internas=n, criterio=razon, **regs[k]))
            for j, s in enumerate(te):
                verdad = met.at[s, y]
                if pd.isna(verdad):
                    continue
                sal.append(dict(fold=nombre, cultivo=s, grupo=gr[s], objetivo=y, verdad_mM=verdad,
                                elegido=modelo, seleccion_anidada=est[modelo][j, k], **{c: p[j, k] for c, p in est.items()}))
    guardar(pd.DataFrame(ajustes), "atributos_por_particion.csv.gz")
    guardar(pd.DataFrame(elecciones), "seleccion_anidada.csv")
    tabla = pd.DataFrame(sal)
    guardar(tabla, "paneles_predicciones.csv.gz")
    metricas = []
    for (serie, y), z in tabla.groupby([tabla.fold.str[0], "objetivo"]):
        for c in [*MODELOS, "seleccion_anidada", "Ridge_3met_1prot"]:
            base = "Ridge_3met" if c == "Ridge_3met_1prot" else "mediana"
            a = z.dropna(subset=[c, base])
            error = a[c]-a.verdad_mM
            ref = a[base]-a.verdad_mM
            delta = error.abs()-ref.abs()
            metricas.append(dict(validacion=serie, objetivo=y, modelo=c, referencia=base, intentos=len(z), n=len(a),
                                 grupos=a.grupo.nunique(), bloques=a.fold.nunique(), MAE_mM=error.abs().mean(),
                                 RMSE_mM=np.sqrt((error**2).mean()), sesgo_mM=error.mean(), MAE_referencia=ref.abs().mean(),
                                 delta_MAE_mM=delta.mean(), delta_MAE_medio_por_grupo=delta.groupby(a.grupo).mean().mean()))
    guardar(pd.DataFrame(metricas), "paneles_validacion.csv")
