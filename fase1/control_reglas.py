"""Reproduce también las tres reglas de respaldo del segundo cuaderno en las mismas máscaras."""
import numpy as np
import pandas as pd

from protocolo import estrategias
from protocolo.datos import PRIV, leer_matriz


def reproducir_reglas(procesos):
    ruta = PRIV / "revision" / "validacion.csv.gz"
    claves = ["fold", "evento", "estrategia"]

    def leer():
        tabla = pd.read_csv(ruta, float_precision="round_trip")
        return tabla[tabla.estrategia.isin(estrategias.PRINCIPALES)].set_index(claves).sort_index()

    anterior = leer() if ruta.is_file() else None
    estrategias.ejecutar(procesos)
    nueva = leer()
    if anterior is not None:
        pd.testing.assert_index_equal(nueva.index, anterior.index)
        for columna in ("verdad", "pred"):
            np.testing.assert_allclose(nueva[columna], anterior[columna], atol=1e-12, rtol=2e-11, equal_nan=True)
        pd.testing.assert_frame_equal(nueva[["estado", "metodo"]], anterior[["estado", "metodo"]])
    z = nueva.reset_index()
    ish = leer_matriz("ishii")
    verdad = [ish.at[s, y] for s, y in zip(z.cultivo, z.objetivo)]
    np.testing.assert_allclose(z.verdad, verdad, atol=1e-12)
    adicionales = ["Respaldo_KNN", "Respaldo_interno", "Jerarquica"]
    t = z[z.estrategia.isin(adicionales)].copy()
    t["metodo_aplicado"] = t.metodo
    t["metodo"] = t.estrategia
    t["motivo"] = t.estado + ":" + t.nivel
    return t.rename(columns={"IQR": "IQR_train"}), anterior is not None
