"""Ajustes descriptivos con mediciones originales; la predicción externa se evalúa aparte."""
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata, t

from fase1.asociaciones import permutaciones
from .datos import MIN_GRUPOS, MIN_PARES, SALIDA, guardar


def ajustar_fdr(tabla, columna):
    ok = tabla[columna].notna()
    for metodo in ("bh", "by"):
        clave = f"{columna}_q_{metodo}"
        tabla[clave] = np.nan
        if ok.any():
            tabla.loc[ok, clave] = false_discovery_control(tabla.loc[ok, columna].to_numpy(), method=metodo)


def pendientes_al_omitir(x, y, codigos):
    # Suficientes estadísticos: omitir una perturbación completa, no una corrida técnica.
    sumas = np.array([np.bincount(codigos, weights=v) for v in
                      (np.ones_like(x), x, y, x*x, x*y)])
    n, sx, sy, sxx, sxy = sumas.sum(axis=1)[:, None] - sumas
    with np.errstate(divide="ignore", invalid="ignore"):
        den = sxx - sx*sx/n
        b = (sxy-sx*sy/n)/den
    return b[(n >= 5) & (den > 0) & np.isfinite(b)]


def analizar(met, prot, meta):
    x, ys = prot.to_numpy(), met.to_numpy()
    grupos = meta.grupo.astype(str).to_numpy()
    series = meta.serie_familia.astype(str).to_numpy()
    q = meta.q_C.to_numpy(float)
    tabla = pd.read_csv(SALIDA/"multiomics_missingness.csv")
    nulos = tabla[~tabla.elegible_ajuste][["objetivo", "proteina",
                                           "motivo", "ambos_medidos", "grupos_con_pares"]]
    pares = []
    for j, gene in enumerate(prot):
        for k, y in enumerate(met):
            ok = np.isfinite(x[:, j]) & np.isfinite(ys[:, k])
            if ok.sum() >= MIN_PARES and len(set(grupos[ok])) >= MIN_GRUPOS and np.ptp(x[ok, j]) and np.ptp(ys[ok, k]):
                pares.append((ok.tobytes(), j, k))
    resultados = []
    for mascara, j, k in sorted(pares):
        ok = np.frombuffer(mascara, dtype=bool)
        a, b = x[ok, j], ys[ok, k]
        gs, gc = np.unique(grupos[ok], return_inverse=True)
        ss, sc = np.unique(series[ok], return_inverse=True)
        ng, n = len(gs), len(a)
        ac, bc = a-a.mean(), b-b.mean()
        sxx, syy = ac@ac, bc@bc
        beta = (ac@bc)/sxx
        inter = b.mean()-beta*a.mean()
        e = bc-beta*ac
        score = np.bincount(gc, weights=ac*e)
        se = np.sqrt((score@score) * ng/(ng-1) * (n-1)/(n-2))/sxx
        dif = t.ppf(.975, ng-1)*se
        ranks_a, ranks_b = rankdata(a), rankdata(b)
        ranks_a -= ranks_a.mean()
        ranks_b -= ranks_b.mean()
        dot = ranks_a@ranks_b
        rho = dot / (np.linalg.norm(ranks_a)*np.linalg.norm(ranks_b))
        idx, total, modo = permutaciones(tuple(grupos[ok]), tuple(series[ok]))
        p = np.nan
        if idx is not None:
            distancia = np.einsum("ij,j->i", ranks_b[idx], ranks_a, optimize=False)
            extremos = (np.abs(distancia) >= abs(dot)-1e-9).sum()
            p = extremos/len(idx) if modo == "exacta" else (1+extremos)/(1+len(idx))
        r2 = (ac@bc)**2/(sxx*syy)
        h = 1/n+ac*ac/sxx
        mse = (e@e)/(n-2)
        cook = ((e**2)/(2*mse))*h/np.maximum(1-h, 1e-10)**2 if mse > 0 else np.zeros(n)
        astd = ac/np.sqrt(sxx/n)
        design = np.column_stack((np.ones(n), astd, astd**2))
        if np.linalg.matrix_rank(design) == 3:
            res2 = b-design@np.linalg.lstsq(design, b, rcond=None)[0]
            extra = max(0, 1-res2@res2/syy-r2)
        else:
            extra = np.nan
        rg, rs = pendientes_al_omitir(a, b, gc), pendientes_al_omitir(a, b, sc)
        qok = np.isfinite(q[ok])
        dummies = pd.get_dummies(series[ok][qok], drop_first=True, dtype=float).to_numpy()
        cq = np.column_stack([np.ones(qok.sum()), a[qok], q[ok][qok], dummies])
        ajuste = np.nan
        simple_q = np.nan
        if len(cq) > cq.shape[1]+2 and np.linalg.matrix_rank(cq) == cq.shape[1]:
            ajuste = np.linalg.lstsq(cq, b[qok], rcond=None)[0][1]
            simple_q = np.linalg.lstsq(cq[:, :2], b[qok], rcond=None)[0][1]
        resultados.append(dict(objetivo=met.columns[k], proteina=prot.columns[j], motivo="elegible",
                               ambos_medidos=n, grupos_con_pares=ng, series=len(ss), pendiente=beta, intercepto=inter,
                               pearson=(ac@bc)/np.sqrt(sxx*syy), r2=r2, ic95_inf=beta-dif, ic95_sup=beta+dif,
                               p_pendiente=2*t.sf(abs(beta/se), ng-1) if se > 0 else np.nan,
                               rho=rho, p_rho=p, prueba_rho=modo, permutaciones=0 if idx is None else len(
                                   idx),
                               r2_adicional_cuadratico=extra, cook_max=cook.max(), cultivo_cook_max=met.index[ok][cook.argmax()],
                               rmse_residuos_mM=np.sqrt(np.mean(e**2)), fraccion_signo_grupos=np.mean(np.sign(rg) == np.sign(beta)) if len(rg) else np.nan,
                               fraccion_signo_series=np.mean(
                                   np.sign(rs) == np.sign(beta)) if len(rs) else np.nan,
                               pendiente_qC_y_serie=ajuste, pendiente_simple_mismos_cultivos_qC=simple_q,
                               n_ajuste_qC=int(qok.sum()), apta_log=bool((a > 0).all() and (b > 0).all())))
    tabla = pd.concat([pd.DataFrame(resultados), nulos],
                      ignore_index=True).sort_values(["objetivo", "proteina"])
    ajustar_fdr(tabla, "p_pendiente")
    ajustar_fdr(tabla, "p_rho")
    guardar(tabla, "protein_metabolite_regressions.csv")
    guardar(tabla[["objetivo", "proteina", "motivo", "ambos_medidos", "grupos_con_pares", "rho", "prueba_rho",
                   "permutaciones", "p_rho", "p_rho_q_bh", "p_rho_q_by"]], "protein_metabolite_spearman.csv")
    return tabla
