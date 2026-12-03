"""Comparabilidad descriptiva de predictores experimentales por perturbación y fuente."""
from math import comb

import numpy as np
import pandas as pd
from scipy.stats import PermutationMethod, false_discovery_control, mannwhitneyu

from .matriz import identidad


def contraste_independiente(a, b):
    """Las series contienen una mediana física por perturbación, con su identificador."""
    mixtas = a.index.intersection(b.index)
    a, b = a.drop(mixtas), b.drop(mixtas)
    va, vb = a.to_numpy(), b.to_numpy()
    na, nb = len(a), len(b)
    resultado = dict(n_grupos_A=na, n_grupos_B=nb, n_mixtas=len(mixtas),
                     grupos_mixtos="|".join(map(str, mixtas)), U=np.nan, p=np.nan,
                     r_biserial=np.nan, metodo=None)
    for grupo, valores in [("A", va), ("B", vb)]:
        q1, mediana, q3 = np.percentile(valores, [25, 50, 75]) if len(valores) else [np.nan]*3
        resultado.update({f"mediana_{grupo}": mediana, f"iqr_{grupo}": q3-q1})
    if min(na, nb) < 2:
        return dict(resultado, estado="menos_de_dos_perturbaciones_por_grupo")
    distintos = np.unique(np.concatenate([va, vb])).size
    if distintos == 1:
        return dict(resultado, estado="predictor_constante")
    # En muestras pequeñas con empates usamos la prueba exacta por permutación
    # si SciPy puede enumerar todas las particiones dentro de su presupuesto habitual.
    metodo = "auto"
    if min(na, nb) < 10 and distintos < na + nb and comb(na+nb, na) <= 9999:
        metodo = PermutationMethod(n_resamples=np.inf, batch=256)
    prueba = mannwhitneyu(va, vb, alternative="two-sided", method=metodo)
    return dict(resultado, U=prueba.statistic, p=prueba.pvalue, estado="evaluable",
                r_biserial=2*prueba.statistic/(na*nb)-1,
                metodo="auto" if metodo == "auto" else "permutacion_exacta_SciPy")


def grupos_comparacion(base, objetivo, muestras):
    conocidos = muestras.observado_mM.gt(0)
    candidatos = muestras.index[muestras.candidata & (identidad(base, objetivo) != "requiere_revision")]
    ishii = base.principal[conocidos.loc[base.principal]]
    yield "Ishii", ishii, candidatos
    if objetivo.startswith("comun:"):
        gerosa = base.gerosa[conocidos.loc[base.gerosa]]
        if len(gerosa):
            yield "MMC2_vs_Ishii", gerosa, candidatos


def mannwhitney_predictores(base, objetivo, muestras):
    predictores = base.series.index.difference(base.incompatibles(objetivo), sort=False)
    # Las unidades físicas se conservan. Solo entran mediciones utilizables del predictor.
    fisica = base.fisica[predictores].where(base.x[predictores].notna())
    filas = []
    for contraste, ids_a, ids_b in grupos_comparacion(base, objetivo, muestras):
        xa, xb = fisica.loc[ids_a], fisica.loc[ids_b]
        ga = xa.groupby(base.meta.grupo.loc[ids_a]).median()
        gb = xb.groupby(base.meta.grupo.loc[ids_b]).median()
        na, nb = xa.count(), xb.count()
        columnas = predictores if contraste == "Ishii" else predictores[na.gt(0)]
        for c in columnas:
            r = contraste_independiente(ga[c].dropna(), gb[c].dropna())
            filas.append(dict(objetivo=objetivo, contraste=contraste, predictor=c,
                              familia=base.series.at[c, "familia"], unidad=base.series.at[c, "unidad_comparable"],
                              n_mediciones_A=na[c],
                              n_mediciones_B=nb[c], **r))
    tabla = pd.DataFrame(filas)
    tabla["q_BH"] = np.nan
    for _, p in tabla.dropna(subset=["p"]).groupby("contraste").p:
        tabla.loc[p.index, "q_BH"] = false_discovery_control(p, method="bh")
    return tabla
