"""Casos pequeños con verdad conocida y controles contra filtración de información."""
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from fase2.factibilidad import asignaciones, clasificar, comparar
from fase2.paneles import predecir, ajustar_paneles
from fase2.validacion import rectas
from fase2.regresion import pendientes_al_omitir


class FaseDos(unittest.TestCase):
    def test_recta_conocida_y_mediana_solo_sobre_pares(self):
        x = np.arange(1, 17, dtype=float)
        y = 3+2*x
        x[0] = np.nan
        y[2] = np.nan
        y[0] = 1000  # no es un donante pareado
        p, m, ok = rectas(x[:, None], y[:, None], np.arange(16), np.array([[5.], [np.nan]]))
        self.assertAlmostEqual(p[0, 0, 0], 13)
        self.assertTrue(np.isnan(p[1, 0, 0]))
        self.assertAlmostEqual(m[0, 0], np.median(y[np.isfinite(x) & np.isfinite(y)]))
        self.assertTrue(ok[0, 0])
        _, _, admisible = rectas(x[:, None], y[:, None], np.zeros(16), np.array([[5.]]))
        self.assertFalse(admisible[0, 0])

    def test_log_no_inventa_valores_positivos(self):
        x = np.arange(12, dtype=float)
        y = (2*x+1)**2
        p, _, apta = rectas(x[:, None], y[:, None], np.arange(12), np.ones((1, 1)), log=True)
        self.assertFalse(apta[0, 0])
        self.assertTrue(np.isnan(p).all())

    def test_consulta_mutable_no_cambia_otras_predicciones(self):
        x = np.arange(1., 19.)
        train = pd.DataFrame({"y": 2*x+3, "otro": np.sin(x)})
        prot = pd.DataFrame({"enz": x, "otra": np.cos(x)})
        grupo = pd.Series(np.arange(18))
        q = pd.DataFrame({"enz": [5., 7.], "otra": [.3, .4]})
        a, atrib_a = ajustar_paneles(train, prot, grupo, q)
        q.loc[1, "enz"] = 10000
        b, atrib_b = ajustar_paneles(train, prot, grupo, q)
        self.assertEqual(atrib_a, atrib_b)
        self.assertEqual(a["OLS1"][0, 0], b["OLS1"][0, 0])
        self.assertAlmostEqual(a["OLS1"][0, 0], 13)
        self.assertTrue(np.isnan(predecir(x[:, None], 2*x, grupo.to_numpy(), np.array([[np.nan]]))[0]))

    def test_signo_empates_e_intercambios_compatibles(self):
        a = np.array([True]*4+[False]*4)
        s = np.array(["S1"]*8)
        alto = comparar(np.array([5, 6, 7, 8, 1, 2, 3, 4]), a, s)
        self.assertEqual(alto["r_biserial"], 1)
        self.assertAlmostEqual(alto["p_estratos"], 2/70)
        bajo = comparar(np.array([1, 2, 3, 4, 5, 6, 7, 8]), a, s)
        self.assertEqual(bajo["r_biserial"], -1)
        empate = comparar(np.ones(8), a, s)
        self.assertEqual(empate["p_estratos"], 1)
        self.assertEqual(empate["r_biserial"], 0)
        self.assertIsNone(asignaciones(tuple(["S1"]*4+["S2"]*4), tuple(a))[0])

    def test_diagnostico_no_confunde_no_significativo_con_favorable(self):
        prueba = SimpleNamespace(n_A=10, n_B=4, r_biserial=.1, p_estratos=.90)
        e = dict(soporte_externo=10, ventaja_reproducida=False)
        dom = (14, 8, 0, 1, 4, 5, 8)
        self.assertEqual(clasificar(2, dom, e, prueba, True)[0], "Condicionada")
        self.assertEqual(clasificar(6, dom, e, prueba, True)[0], "Riesgosa")
        self.assertEqual(clasificar(np.nan, dom, e, prueba, True)[0], "No evaluable")

    def test_estabilidad_omite_perturbacion_completa(self):
        x = np.arange(12, dtype=float)
        g = np.repeat(np.arange(6), 2)
        y = 2*x+3
        y[:2] += 9
        b = pendientes_al_omitir(x, y, g)
        ref = [np.polyfit(x[g != i], y[g != i], 1)[0] for i in np.unique(g)]
        np.testing.assert_allclose(b, ref, atol=1e-12)
