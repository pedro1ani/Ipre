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
        plan = [dict(id=id, radio90_mM=1.) for id in ["A","B","M"]]
        t = aplicar(plan,Ajustes(pred),ids)
        self.assertEqual(t.configuracion.tolist()[:3], ["A","B","M"])
        self.assertEqual(t.pred_mM.tolist()[:3], [2.,3.,4.])
        self.assertTrue(pd.isna(t.at["d","pred_mM"]))
        self.assertEqual(t.at["b","inferior_mM"],2.)

    def test_sensibilidad_no_retira_originales(self):
        s = pd.DataFrame(dict(observado_mM=[1.,np.nan,4.], final_mM=[1.,10.,4.],
                              advertencia=[None,"fuera_del_rango_observado_Ishii",None]))
        stats = estadisticas(s).query("escala == 'mM'").set_index("etapa")
        self.assertEqual(stats.at["post","n"],3)
        self.assertEqual(stats.iloc[2]["varianza"],stats.at["pre","varianza"])
        self.assertEqual(s.final_mM.iloc[1],10.)
