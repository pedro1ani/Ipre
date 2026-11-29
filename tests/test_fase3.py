"""La verdad oculta jamás llega al modelo, al filtro de dominio ni a la selección del método."""
import unittest

import numpy as np
import pandas as pd

from fase3.diseno import BASE, CLAVES, KNN_BASE, dominio
from fase3.experimentos import enmascarar, evaluar
from fase3.metricas import prueba_pareada
from fase3.modelos import DOM, vecinos
from fase3.regla import aplicar_reglas, radio


class FaseTres(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(23)
        self.m = pd.DataFrame(rng.uniform(.1, 5, (18, 5)), columns=["fum", "pep", "s7p", "succ", "cit"])
        self.p = pd.DataFrame(rng.uniform(.5, 2, (18, 4)), columns=["prot:a", "prot:b", "prot:c", "prot:d"])
        self.m.loc[0, "fum"] = np.nan
        self.m.loc[1, "cit"] = np.nan
        self.gr = pd.Series(np.arange(18), index=self.m.index)
        self.q = pd.DataFrame({"cultivo": [42], "objetivo": ["fum"], "ocultas": ["fum|cit"]})
        self.test = self.m.iloc[[6]].copy().set_axis([42])
        self.pt = self.p.iloc[[6]].copy().set_axis([42])

    def calc(self, test, pt):
        return evaluar(self.m, self.p, self.gr, test, pt, self.q)[:3]

    def test_todos_los_metodos_invariantes_a_las_dos_verdades_ocultas(self):
        a = self.calc(self.test, self.pt)
        otra = self.test.copy()
        otra.loc[42, ["fum", "cit"]] = [9999, 8888]
        b = self.calc(otra, self.pt)
        for va, vb in zip(a, b):
            np.testing.assert_allclose(va, vb, atol=1e-12, equal_nan=True)
        self.assertTrue(np.isfinite(a[0][0, CLAVES.index("M5/Bayes")]))
        with self.assertRaises(ValueError):
            enmascarar(self.test, self.q.assign(ocultas="fum|desconocido"))

    def test_filtro_de_dominio_no_cambia_una_prediccion_aceptada(self):
        bajo = self.pt.copy()
        bajo[:] = 1.2
        a = self.calc(self.test, bajo)
        j, k = CLAVES.index("M5/Bayes"), CLAVES.index("M6/Bayes")
        self.assertAlmostEqual(a[0][0, j], a[0][0, k])
        fuera = self.pt.copy()
        fuera[:] = 50
        b = self.calc(self.test, fuera)
        self.assertTrue(np.isnan(b[0][0, k]))
        self.assertIn(b[1][0, k], [DOM, 8])

    def test_sin_proteinas_no_hay_predicciones_multiómicas_primarias(self):
        a = self.calc(self.test, self.pt*np.nan)[0]
        for c in ("M2", "M3", "M4", "M5", "M6"):
            for m in ("KNN3", "Lineal", "Bayes", "Iterativo"):
                self.assertFalse(np.isfinite(a[0, CLAVES.index(c+"/"+m)]))
        self.assertTrue(np.isfinite(a[0, CLAVES.index(BASE)]))

    def test_KNN_no_usa_donante_sin_solapamiento_en_ambos_bloques(self):
        x = np.array([[1., np.nan], [2, np.nan], [np.nan, 3], [np.nan, 4], [4, 8], [5, 7]])
        pred, _ = vecinos(np.arange(6.), x, np.array([[2., 4.]]), 1)
        self.assertTrue(np.isnan(pred[0]))

    def test_radio_y_prueba_cambian_por_grupo_no_por_numero_de_replicas(self):
        es = np.arange(1, 10)
        self.assertEqual(radio(es, es), radio(np.repeat(es, 4), np.repeat(es, 4)))
        self.assertTrue(np.isnan(radio(es[:8], es[:8])))
        self.assertAlmostEqual(prueba_pareada(-np.ones(6))[0], 2/64)

    def test_regla_rechaza_incertidumbre_o_ausencia_no_autorizada(self):
        q = pd.DataFrame(dict(cultivo=["X"], objetivo=["fum"], perfil=["todos"], IQR_train=[1.]))
        reg = pd.DataFrame(dict(objetivo=["fum"], perfil=["todos"], clave=[BASE], orden=[1],
                                habilitada=[True], radio90=[2.5], motivo=["general"]))
        p = np.ones((1, len(CLAVES)))
        e = np.zeros(p.shape, dtype=int)
        s = p*np.nan
        self.assertEqual(aplicar_reglas(q, p, e, s, reg).estado.iloc[0], "abstencion")
        reg["radio90"] = .2
        self.assertEqual(aplicar_reglas(q.assign(verdad=9999), p, e,
                         s, reg).estado.iloc[0], "sustitucion_general")
        a = pd.DataFrame({"fum": ["assay_not_performed"]}, index=["X"])
        self.assertEqual(aplicar_reglas(q, p, e, s, reg, a).motivo.iloc[0], "ausencia_no_autorizada")
