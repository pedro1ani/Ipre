"""Regresión OLS sobre casos completos; no inventa covariables ausentes."""
import numpy as np
from scipy.stats import rankdata


def ajustar(x, y, consulta, media, escala):
    ok = np.isfinite(y) & np.isfinite(x).all(axis=1)
    a, b = x[ok], y[ok]
    n, p = a.shape
    if n < 2*p+2 or np.ptp(b) == 0:
        return None
    X = np.column_stack([np.ones(n), a])
    if np.linalg.matrix_rank(X) < p+1:
        return None
    condicion = np.linalg.cond(X)
    if condicion > 30:
        return None
    coef = np.linalg.lstsq(X, b, rcond=None)[0]
    fit = X @ coef
    res = b-fit
    pred = coef[0]+consulta@coef[1:]
    # exp(mu) representa el centro geométrico; es mediana si el residuo tiene mediana cero.
    factor = np.exp(res*escala).mean()
    hetero = np.nan
    if np.ptp(fit)>1e-10 and np.ptp(abs(res))>1e-10:
        hetero = np.corrcoef(rankdata(fit), rankdata(abs(res)))[0,1]
    return pred, dict(n=n, p=p, coef=coef.tolist(), condicion=condicion,
                      residuos_train_z=res.tolist(), intercepto_z=float(coef[0]),
                      r2_ajuste=1-res@res/np.sum((b-b.mean())**2),
                      rho_abs_residuo_ajuste=hetero, factor_media=factor,
                      sd_residuo_z=np.sqrt(res@res/(n-p-1)))
