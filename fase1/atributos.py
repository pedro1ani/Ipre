"""Reglas fijas para comparar predictores. Solo reciben los cultivos de ajuste."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from protocolo.diseno import elegibilidad

ESTRATEGIAS = ("S0", "S1", "S2", "S3", "S4", "S5", "S6", "Ponderada", "Estable", "No_redundante")
METODOS = ("KNN3", "KNN5", "Iterativo", "BayesianRidge")


@dataclass
class Relaciones:
    elegibles: list
    rho: pd.DataFrame
    pares: pd.DataFrame
    estabilidad: pd.DataFrame
    observados: pd.Series


def relaciones(train, grupos):
    criterios = elegibilidad(train, grupos)
    cols = criterios.index[criterios.elegible].tolist()
    datos = train[cols]
    r = datos.corr(method="spearman", min_periods=5)
    presencia = datos.notna().astype(int)
    grupos = grupos.loc[train.index]
    signos = np.zeros(r.shape)
    omisiones = np.zeros(r.shape)
    for grupo in grupos.unique():
        omitida = datos.loc[grupos.ne(grupo)].corr(method="spearman", min_periods=5).to_numpy()
        ok = np.isfinite(omitida)
        signos += ok & (np.sign(omitida) == np.sign(r.to_numpy()))
        omisiones += ok
    estable = np.divide(signos, omisiones, out=np.full(r.shape, np.nan), where=omisiones >= 5)
    return Relaciones(cols, r, presencia.T @ presencia, pd.DataFrame(estable, index=cols, columns=cols), datos.count())


def seleccionar(rel, y):
    if y not in rel.elegibles:
        return {s: [] for s in ESTRATEGIAS}
    cols = [c for c in rel.elegibles if c != y]
    rr = rel.rho.loc[cols, y].abs()
    # Orden léxico fijo en empates; la ponderación del control favorece pares más frecuentes.
    def ordenar(score):
        return score.dropna().sort_index().sort_values(ascending=False, kind="stable").index.tolist()

    orden = ordenar(rr)
    ponderado = rr * rel.pares.loc[cols, y] / rel.observados[y]
    estable = ordenar(ponderado * rel.estabilidad.loc[cols, y])
    sin_redundancia = []
    for c in estable:
        anteriores = rel.rho.loc[c, sin_redundancia].abs()
        if anteriores.notna().all() and anteriores.lt(.90).all():
            sin_redundancia.append(c)
        if len(sin_redundancia) == 3:
            break
    seleccion = {"S0": cols, "Ponderada": ordenar(ponderado)[:3], "Estable": estable[:3],
                 "No_redundante": sin_redundancia}
    for j, umbral in enumerate((.30, .50, .70), 1):
        seleccion[f"S{j}"] = [x for x in orden if rr[x] >= umbral]
    for j, k in enumerate((3, 5, 10), 4):
        seleccion[f"S{j}"] = orden[:k]
    return seleccion
