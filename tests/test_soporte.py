import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from ipre.completar import soporte_cultivo
from ipre.estudio import Opcion


class Soporte(unittest.TestCase):
    def test_donantes_reales_y_atributos_compartidos(self):
        t = pd.DataFrame({"y":[1, 2, 3, 4, np.nan, 5], "x":[2, 4, 8, np.nan, 12, 100],
                          "z":[1, np.nan, 4, 9, np.nan, 20]}, index=list("abcdqg"))
        b = SimpleNamespace(x=t, fisica=t, principal=t.index[:-1], gerosa=t.index[-1:])
        r = soporte_cultivo(b, "y", "q", Opcion("A","C1",2,"knn",3), ["x","z"])
        self.assertEqual(r["donantes_con_solapamiento"], 3)
        self.assertEqual(r["atributos_compartidos_max"], 1)
        self.assertFalse(r["por_predictor"]["x"]["en_rango"])
        self.assertIsNone(r["por_predictor"]["z"]["valor"])
        self.assertAlmostEqual(r["por_predictor"]["x"]["q90"], 7.2)
        g = soporte_cultivo(b, "y", "q", Opcion("B","C1",1,"ols"), ["x"])
        self.assertEqual(g["donantes_con_solapamiento"], 4)
        self.assertTrue(g["por_predictor"]["x"]["en_rango"])

    def test_soporte_externo_usa_solo_donantes_de_entrenamiento(self):
        ids = pd.Index(["donante", "reservado", "consulta"])
        t = pd.DataFrame({"y": [1., 2., 3.], "x": [2., 80., 64.]}, index=ids)
        base = SimpleNamespace(x=t, fisica=t, principal=ids, gerosa=ids[:0])
        soporte = soporte_cultivo(base, "y", "consulta", Opcion("A", "C5", 1, "ols"), ["x"],
                                 entrenamiento_ishii=ids[:1])
        x = soporte["por_predictor"]["x"]
        self.assertEqual((x["n_donantes"], x["minimo"], x["maximo"]), (1, 2., 2.))
        self.assertFalse(x["en_rango"])
