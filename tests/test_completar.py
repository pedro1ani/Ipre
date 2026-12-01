import unittest

import numpy as np
import pandas as pd

from ipre.completar import comprobar
from ipre.comparar_final import descriptivos


class AplicacionReal(unittest.TestCase):
    def setUp(self):
        self.original = pd.DataFrame({"y": [0., np.nan, 4.]}, index=["a", "b", "c"])
        self.final = self.original.fillna(2.)
        self.log = pd.DataFrame([dict(muestra="b", objetivo="y", estado="estimacion_con_soporte",
                                      candidata=True, cohorte="Ishii_principal", pred_mM=2.,
                                      pred_z=np.log(2), escala_log=1., media_log=0.,
                                      inferior_mM=1., superior_mM=3.)])

    def test_aplica_solo_a_candidatas(self):
        comprobar(self.original, self.final, self.log)
        for columna, valor in [("candidata",False), ("cohorte","Gerosa_estacionaria"),
                               ("pred_z",1.), ("superior_mM",0.)]:
            with self.subTest(columna=columna), self.assertRaises(AssertionError):
                comprobar(self.original, self.final, self.log.assign(**{columna:valor}))
        alterada = self.final.copy()
        alterada.at["a","y"] = 1.
        with self.assertRaises(AssertionError):
            comprobar(self.original, alterada, self.log)

    def test_distribucion_y_cero_original(self):
        pre, post = descriptivos(self.original).loc["y"], descriptivos(self.final).loc["y"]
        self.assertEqual(pre["n"],2)
        self.assertEqual(post["n"],3)
        self.assertAlmostEqual(post["media"],2.)
        self.assertAlmostEqual(pre["varianza"],8.)
        self.assertAlmostEqual(post["varianza"],4.)
