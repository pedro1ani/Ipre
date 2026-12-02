import unittest

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ipre.asociaciones import paneles, vector
from ipre.estudio import MEDIANA, ajustar_particion, particiones
from ipre.matriz import Base, buscar, resolver
from ipre.referencias import estimar
from ipre.regresiones import ajustar
from ipre.seleccion import calibracion, parear, seleccionar


class Estudio(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b = Base()

    def test_identificador_y_homologacion_solo_documental(self):
        b = self.b
        self.assertEqual(resolver(b, "fumarato"), "comun:fum")
        self.assertEqual(resolver(b, "ISHII:metabolites:29"), "comun:fum")
        for termino in ["malato", "f6p", "citrate"]:
            with self.subTest(termino=termino):
                self.assertGreater(buscar(b, termino).serie_modelo.nunique(), 1)
                with self.assertRaisesRegex(ValueError, "varias series"):
                    resolver(b, termino)
        self.assertEqual(resolver(b, "malato", lambda _: "MMC2:mal-L"), "MMC2:mal-L")
        self.assertFalse(buscar(b, "inexistente123").size)

    def test_spearman_empates_ausencias_procedencia(self):
        x = pd.DataFrame({"y": [2, 1, 1, 4, np.nan, 5], "a": [3, np.nan, 1, 2, 1, 9],
                          "c": 2., "d": [np.nan]*6})
        r = vector(x, "y", [0, 1, 2], [3, 4, 5], x.notna().mean())
        z = x[["a","y"]].dropna()
        self.assertAlmostEqual(r.at["a","rho"], spearmanr(z.a,z.y).statistic)
        self.assertEqual((r.at["a","n_ishii"], r.at["a","n_gerosa"]),(2,2))
        self.assertTrue(np.isnan(r.at["c","rho"]) and np.isnan(r.at["d","q_BH"]))
        self.assertNotIn("y", r.index)

    def test_redundancia_y_soporte_real(self):
        x = pd.DataFrame({"a":range(8), "copia":range(8), "b":[1,3,5,7,2,4,6,8]})
        r = pd.DataFrame({"puntaje":[3,2,1], "familia":"metabolitos"}, index=x.columns)
        panel = list(paneles(x,r,{"C1":("metabolitos",)}))
        self.assertEqual(panel[-1][2], ("a","b"))
        a = np.arange(8.)[:,None]
        self.assertIsNone(ajustar(np.hstack([a,a]), a[:,0], np.ones((1,2)),0,1))
        q = np.array([[2.5],[np.nan]])
        for m in ["ols", "knn", "iterativo"]:
            pred, _, _ = estimar(m,3,a,a[:,0],q,1)
            self.assertTrue(np.isfinite(pred[0]) and np.isnan(pred[1]))
        self.assertIsNone(estimar("knn", 5, a[:3], a[:3,0], q,1))

    def test_no_fuga_del_objetivo_ni_de_los_grupos(self):
        b, y = self.b, "comun:fum"
        tr, te = next(particiones(b.principal, b.meta.grupo,5))
        self.assertFalse(set(b.meta.loc[tr,"grupo"]) & set(b.meta.loc[te,"grupo"]))
        a = ajustar_particion(b,y,tr,te)
        prevx, prevc = b.x.loc[te, y].copy(), b.fisica.loc[te,y].copy()
        try:
            b.x.loc[te,y], b.fisica.loc[te,y] = 100., 1e42
            nuevo = ajustar_particion(b,y,tr,te)
            pd.testing.assert_frame_equal(a.pred,nuevo.pred)
            self.assertEqual(a.fichas[MEDIANA.id],nuevo.fichas[MEDIANA.id])
        finally:
            b.x.loc[te,y], b.fisica.loc[te,y] = prevx, prevc
        with self.assertRaises(ValueError):
            ajustar_particion(b,y,tr,tr[:1])

    def test_calibracion_pareada_y_grupos_insuficientes(self):
        e = pd.Series(range(1, 12),dtype=float)
        radio,cob = calibracion(e,e.index.to_series())
        self.assertEqual(radio, 11.)
        self.assertAlmostEqual(cob, 10/11)
        self.assertTrue(np.isnan(calibracion(e[:8], e.index.to_series()[:8])[0]))
        t = pd.DataFrame(dict(verdad_mM=[2.,3.,50.], a=[2.,2.,np.nan], b=[3.,3.,11.],
                              grupo=["a","b","c"],bloque=[0,1,2]))
        d=parear(t,"a","b")
        self.assertEqual(d["n_comunes"],2)
        self.assertEqual(d["delta_MAE_mM"],0.)
        plan, reglas, _=seleccionar(self.b,"comun:nadh",self.b.principal)
        self.assertFalse(plan)
        self.assertTrue(reglas.motivo.str.startswith("sin_verdades").all())
