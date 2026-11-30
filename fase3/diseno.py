"""Entradas, paneles y dominio: todas las decisiones reciben solo cultivos de entrenamiento."""
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from protocolo.datos import PRIV, SEMILLA, leer_matriz
from protocolo.diseno import elegibilidad

SALIDA = PRIV / "aporte_datos"
CONFIGS = ("M0", "M1", "M2", "M3", "M4", "M5", "M6")
MODELOS = ("KNN3", "Lineal", "Bayes", "Iterativo")
BASE = "Control/Mediana"
KNN_BASE = "M1/KNN3"
SENS = "Sensibilidad/Bayes_proteinas_estimadas"
CLAVES = [BASE, *(f"{c}/{m}" for c in CONFIGS for m in MODELOS),
          "M4/KNN3_sin_balance", "M5/KNN3_sin_balance", SENS]
MIN_N, MIN_G = 10, 5
NIVEL = .90

# M1 reduce el panel metabólico; M6 agrega proteínas medidas y exige su dominio.
REFERENCIAS = {f"{alt}/{m}": f"{base}/{m}"
               for alt, base in [("M1", "M0"), ("M6", "M1")] for m in MODELOS}


def entradas():
    m = leer_matriz("ishii")
    p = leer_matriz("auxiliares").reindex(m.index).filter(like="prot:")
    assert m.index.is_unique and p.columns.is_unique and len(p.columns) == 67
    return m, p, leer_matriz("metadatos").loc[m.index]


def guardar(tabla, nombre):
    p = SALIDA / nombre
    p.parent.mkdir(parents=True, exist_ok=True)
    kwargs = {"compression": {"method": "gzip", "mtime": 0}} if str(p).endswith(".gz") else {}
    tabla.to_csv(p, index=False, **kwargs)


def paneles(met, prot, grupos):
    """Los paneles íntegros no usan correlación. El filtro estadístico elige hasta tres por bloque."""
    xt = pd.concat([met, prot], axis=1)
    med = xt.notna().astype(int)
    pares = med.T @ med
    n = med.sum()
    ngr = med.groupby(grupos.loc[xt.index]).max().sum()
    apta = (n >= MIN_N) & (ngr >= MIN_G) & (xt.nunique() >= 2)
    eleg_m = list(elegibilidad(met, grupos).query("elegible").index)
    eleg_p = [p for p in prot if apta[p]]
    rho = xt.corr(method="spearman", min_periods=5)
    train = {}
    for y in met:
        ms = [c for c in eleg_m if c != y]
        # Para proteínas se conserva el soporte pareado de la fase II.
        paired = prot.notna().loc[met[y].notna()]
        ng = paired.groupby(grupos.loc[paired.index]).any().sum()
        ps = [p for p in eleg_p if pares.at[p, y] >= MIN_N and ng.get(p, 0) >= MIN_G
              and np.isfinite(rho.at[p, y])]

        def top(cols):
            s = (rho.loc[cols, y].abs() * pares.loc[cols, y] / max(1, n[y])).dropna()
            return list(s.sort_index().sort_values(ascending=False, kind="stable").head(3).index)
        a, b = top(ms), top(ps)
        train[y] = dict(apto=bool(apta[y]), original=y in eleg_m,
                        panel={"M0": (ms, []), "M1": (a, []), "M2": ([], ps), "M3": ([], b),
                               "M4": (ms, ps), "M5": (a, b), "M6": (a, b)})
    return train


def dominio(ym, p, grupos, consulta):
    """Usar solo la proteína medida: rango de sus pares y cambio de rangos A/B en el entrenamiento."""
    valido = np.ones(len(consulta), bool)
    resumen = []
    for nombre in p:
        x = p[nombre]
        pares = x[ym.notna()].dropna()
        obs = ym.notna().groupby(grupos).agg(["all", "any"])
        # Un grupo mixto no aporta dos observaciones independientes.
        v = x.groupby(grupos).median()
        a, b = v[obs["all"]].dropna().to_numpy(), v[~obs["any"]].dropna().to_numpy()
        efecto = np.nan
        if min(len(a), len(b)) >= 3:
            d = np.sign(a[:, None]-b[None, :])
            efecto = d.mean()  # equivale a 2 U_A / (n_A n_B) - 1, también con empates
        bajo, alto = pares.min(), pares.max()
        vq = consulta[nombre].to_numpy()
        ok = np.isfinite(vq) & (vq >= bajo) & (vq <= alto)
        if np.isfinite(efecto) and abs(efecto) >= .50:
            ok[:] = False
        valido &= ok
        resumen.append((nombre, bajo, alto, len(a), len(b), efecto))
    return valido, resumen
