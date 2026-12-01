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

    def test_sensibilidad_retiro_solo_marcadas(self):
        from ipre.comparar_final import sensibilidad_extremos

        imp = self.log.assign(fuera_del_rango_Ishii=True)
        antes = self.final.copy()
        tabla = sensibilidad_extremos(self.original, self.final, imp).set_index("etapa")
        self.assertEqual(tabla.at["post_todas", "n"], 3)
        self.assertEqual(tabla.at["post_sin_marcadas", "n"], 2)
        pd.testing.assert_frame_equal(self.final, antes)
        with self.assertRaises(ValueError):
            sensibilidad_extremos(self.original, self.final, imp.assign(muestra="a"))

    def test_registros_reconstruidos(self):
        """El contrato de los artefactos se comprueba tras ejecutar el notebook en CI."""
        from ipre.matriz import RAIZ

        salida = RAIZ / "resultados"
        destino = salida / "final"
        if not (destino / "sensibilidad.csv").is_file():
            self.skipTest("Requiere ejecutar las tres etapas en un checkout limpio")
        def matriz(ruta):
            return pd.read_csv(ruta, index_col=0, float_precision="round_trip")
        antes = matriz(salida / "matriz_comparable.csv.gz")
        despues = matriz(destino / "matriz_final.csv.gz")
        log = pd.read_csv(destino / "imputaciones.csv.gz")
        comparar = pd.concat([log, pd.read_csv(destino / "abstenciones.csv.gz")], ignore_index=True)
        comprobar(antes, despues, comparar)
        self.assertFalse(comparar.duplicated(["muestra","objetivo"]).any())
        etiquetas = matriz(destino / "procedencia_final.csv.gz")
        for i in log.itertuples():
            self.assertEqual(etiquetas.at[i.muestra, i.objetivo], i.estado)
            self.assertTrue(pd.notna(i.registro_fuente) and pd.notna(i.modelo))
        p = pd.read_csv(salida / "estudio/predicciones.csv.gz")
        self.assertTrue(p.groupby(["muestra","objetivo"]).escenario.nunique().eq(2).all())
        self.assertTrue(p.groupby(["escenario","grupo"]).fold.nunique().eq(1).all())
        sensibilidad = pd.read_csv(destino / "sensibilidad.csv")
        n = sensibilidad.pivot(index="objetivo", columns="etapa", values="n")
        self.assertEqual((n.post_todas - n.post_sin_marcadas).sum(),
                         int(log.fuera_del_rango_Ishii.sum()))
