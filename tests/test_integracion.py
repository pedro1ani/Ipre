import unittest

import numpy as np
import pandas as pd

from ipre.matriz import datos
from ipre.transformar import a_mM, estandarizar, transformar


class Integracion(unittest.TestCase):
    def test_fuentes(self):
        t, meta, h = datos()
        self.assertEqual(meta.cohorte.value_counts().to_dict(),
                         {"Ishii_principal": 30, "Gerosa_estacionaria": 8, "Ishii_WT_otra_dilucion": 4})
        self.assertEqual(len(h), 20)
        self.assertFalse(t.duplicated(["muestra", "serie_modelo"]).any())
        self.assertEqual(t.query("muestra=='RF03' and tipo=='proteina'").serie.nunique(), 5)
        self.assertFalse((t.fuente.eq("MMC2") & t.tipo.eq("proteina")).any())
        g = t.query("fuente=='MMC2' and tipo=='intracellular'")
        np.testing.assert_allclose(g.valor / 2.3, g.comparable, equal_nan=True)

    def test_mascara_y_escala(self):
        x = pd.DataFrame({"a": [1., 2., 1e9], "b": [0., -2., 7.], "f": [-2., 0., 5.]})
        tipos = pd.Series({"a":"intracellular", "b":"proteina", "f":"flujo"})
        log = transformar(x, tipos)
        self.assertTrue(log.b.iloc[:2].isna().all())
        np.testing.assert_array_equal(log.f, x.f)
        z, mu, sd = estandarizar(log, [0,1])
        np.testing.assert_allclose(a_mM(z.a, mu.a, sd.a), x.a)
        x.loc[2, "a"] = 999.
        _, m2, s2 = estandarizar(transformar(x, tipos), [0,1])
        pd.testing.assert_series_equal(mu, m2)
        pd.testing.assert_series_equal(sd, s2)

    def test_integridad_sqlite_y_homologacion(self):
        import hashlib
        from ipre.matriz import AUX, BD, conexion

        for ruta, esperada in [
            (BD, "cf859e4fac1eedcec031b4b9b3d0fc5c8a3a838a4e178135ce64e3cb9173268b"),
            (AUX, "d262b53ab0e03cd81a982d045b61df92e71fdf63ff366ba503c1bcb554f4eaae"),
        ]:
            self.assertEqual(hashlib.sha256(ruta.read_bytes()).hexdigest(), esperada)
            with conexion(ruta) as db:
                self.assertEqual(db.execute("PRAGMA integrity_check").fetchone(), ("ok",))
        t, _, pares = datos()
        compartidas = t.groupby("serie_modelo").fuente.nunique().loc[lambda x: x > 1]
        self.assertEqual(set(compartidas.index), set("comun:" + pares.metabolito))
