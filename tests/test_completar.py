import unittest

import numpy as np
import pandas as pd

from ipre.comparar_final import estadisticas
from ipre.estudio import Ajustes
from ipre.seleccion import aplicar


class Aplicacion(unittest.TestCase):
    def test_jerarquia_y_abstencion(self):
        ids = pd.Index(["a", "b", "c", "d"])
        pred = pd.DataFrame({"A":[2.,np.nan,np.nan,np.nan], "B":[1.,3.,np.nan,np.nan],
                             "M":[9.,9.,4.,np.nan]},index=ids)
        plan = [dict(id=id) for id in ["A","B","M"]]
        soporte = {"B": pd.DataFrame({"inferior_mM":[.8, 2., np.nan, np.nan],
                                       "superior_mM":[1.2, 4., np.nan, np.nan]}, index=ids)}
        t = aplicar(plan,Ajustes(pred, soporte=soporte),ids)
        self.assertEqual(t.configuracion.tolist()[:3], ["A","B","M"])
        self.assertEqual(t.pred_mM.tolist()[:3], [2.,3.,4.])
        self.assertTrue(pd.isna(t.at["d","pred_mM"]))
        self.assertEqual(t.at["b","inferior_mM"],2.)
        self.assertTrue(t.loc[["a","c","d"], "inferior_mM"].isna().all())

    def test_sensibilidad_no_retira_originales(self):
        s = pd.DataFrame(dict(observado_mM=[1.,np.nan,4.], final_mM=[1.,10.,4.],
                              estado=["experimental","estimacion_especifica","experimental"],
                              metodo=[None,"ols",None], advertencia=[None,"fuera_del_rango_observado_Ishii",None]))
        stats = estadisticas(s).query("escala == 'mM'").set_index("etapa")
        self.assertEqual(stats.at["post","n"],3)
        self.assertEqual(stats.at["post_sin_estimaciones_fuera_de_rango","varianza"],stats.at["pre","varianza"])
        self.assertEqual(stats.at["post_especificas","n"],3)
        self.assertEqual(stats.at["post_medianas","n"],2)
        self.assertEqual(s.final_mM.iloc[1],10.)
