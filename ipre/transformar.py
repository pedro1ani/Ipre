"""Escalas de trabajo: la máscara de ausencia se conserva en ambas direcciones."""
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler


def transformar(original, tipos):
    if np.isinf(original.to_numpy()).any():
        raise ValueError("Hay valores infinitos en la matriz experimental")
    x = original.astype(float).copy()
    cols = tipos.index[tipos.isin(["intracellular", "extracellular", "proteina", "ARNm"])]
    x[cols] = np.log(x[cols].where(x[cols] > 0))
    return x


def estandarizar(x, train):
    """Las columnas constantes o vacías en entrenamiento quedan sin escala utilizable."""
    cols = x.columns[x.loc[train].nunique().gt(1)]
    z = pd.DataFrame(np.nan, index=x.index, columns=x.columns)
    if not len(cols):
        return z, pd.Series(dtype=float), pd.Series(dtype=float)
    sc = StandardScaler().fit(x.loc[train, cols])
    z[cols] = sc.transform(x[cols])
    return z, pd.Series(sc.mean_, index=cols), pd.Series(sc.scale_, index=cols)


def a_mM(z, media, escala):
    with np.errstate(over="ignore", under="ignore"):
        c = np.exp(media + escala * np.asarray(z, dtype=float))
    return np.where(np.isfinite(c) & (c > 0), c, np.nan)
