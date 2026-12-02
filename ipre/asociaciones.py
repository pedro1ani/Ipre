"""Spearman de un solo objetivo; los rangos se calculan en cada intersección."""
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata, t


def vector(x, objetivo, ishii, gerosa, disponibilidad):
    y = x[objetivo].to_numpy()
    a = x.to_numpy(dtype=float)
    mascara = np.isfinite(a) & np.isfinite(y[:, None])
    n = mascara.sum(axis=0)
    rho = np.full(a.shape[1], np.nan)
    # Las series de una misma corrida comparten ausencias; reutilizar esos rangos
    # evita calcular la matriz cuadrada de todos los metabolitos y proteínas.
    patrones, grupos = np.unique(mascara.T, axis=0, return_inverse=True)
    for g, filas in enumerate(patrones):
        if filas.sum() < 3:
            continue
        cols = np.flatnonzero(grupos == g)
        rx = rankdata(a[np.ix_(filas, cols)], axis=0)
        ry = rankdata(y[filas])
        rx -= rx.mean(axis=0)
        ry -= ry.mean()
        den = np.linalg.norm(rx, axis=0) * np.linalg.norm(ry)
        rho[cols] = np.divide(ry @ rx, den, out=np.full(len(cols), np.nan), where=den > 0)
    rho = np.clip(rho, -1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = 2 * t.sf(abs(rho) * np.sqrt((n - 2) / (1 - rho**2)), n - 2)
    p[(abs(rho) >= 1-1e-14) & (n >= 3)] = 0.
    d = pd.DataFrame({"rho": rho, "magnitud": abs(rho), "signo": np.sign(rho), "p": p,
                      "n_pares": n, "n_ishii": mascara[x.index.isin(ishii)].sum(axis=0),
                      "n_gerosa": mascara[x.index.isin(gerosa)].sum(axis=0),
                      "disponibilidad": disponibilidad}, index=x.columns).drop(objetivo)
    d["q_BH"] = np.nan
    ok = d.p.notna()
    if ok.any():
        d.loc[ok, "q_BH"] = false_discovery_control(d.loc[ok, "p"], method="bh")
    d["puntaje"] = d.magnitud * np.sqrt(d.n_pares) * d.disponibilidad
    return d.rename_axis("predictor")


def paneles(x, ranking, familias, minimo=4):
    """Solo se calculan asociaciones entre predictores si se intenta combinarlos."""
    orden = ranking.sort_values("puntaje", ascending=False, kind="stable")
    listas = {f: list(g.index) for f, g in orden.groupby("familia")}

    @lru_cache(maxsize=None)
    def compatibles(a, b):
        par = x[[a, b]].dropna()
        if len(par) < minimo or par.nunique().min() < 2:
            return False
        rho = par[a].corr(par[b], method="spearman")
        return np.isfinite(rho) and abs(rho) < .90

    for clave, bloques in familias.items():
        for p in ([1, 2] if len(bloques) == 1 else [len(bloques)]):
            elegidos = []
            for i in range(p):
                candidatos = listas.get(bloques[i % len(bloques)], [])
                siguiente = next((c for c in candidatos if c not in elegidos and
                                  all(compatibles(c, b) for b in elegidos)), None)
                if siguiente is None:
                    break
                elegidos.append(siguiente)
            yield clave, p, tuple(elegidos) if len(elegidos) == p else ()
