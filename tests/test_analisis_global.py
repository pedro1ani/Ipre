import unittest
import numpy as np
import pandas as pd
from ipre.analisis_global import cobertura, pareadas, resumen_error, sensibilidad
from ipre.estudio import MEDIANA

class Global(unittest.TestCase):
    def test_denominador(self):
        s = pd.DataFrame({"serie":["a","b"],"motivo":["elegible"]*2,
                          "tramo":["1-5","6-14"],"faltantes_elegibles":[2,1]})
        a = pd.DataFrame({"serie":["a","a","b"],"estado":["sustitucion_general","abstencion","estimacion_especifica"]})
        t,g = cobertura(s,a)
        self.assertEqual(t.cobertura_total.tolist(),[.5,1.])
        self.assertEqual(g.faltantes_elegibles.sum(),3)

    def test_parear_y_sensibilidad(self):
        a = pd.DataFrame({"bloque":[0,1,2],"grupo":["x","y","z"],"verdad_mM":[1.,2.,3.],
                          "protocolo":["tolerancia_5"]*3,"pred_mM":[1.,12.,np.nan],
                          "configuracion":["a","b",None]},index=pd.Index(["i","j","k"],name="muestra"))
        b = a.assign(id=MEDIANA.id,pred_mM=[2.,3.,4.])
        t = pareadas(a,b).assign(serie=["a","tri","b"],trietanolamina=[False,True,False])
        r = resumen_error(t)
        self.assertEqual(r["comunes"],2)
        self.assertEqual(r["MAE_regla_mM"],5.)
        self.assertEqual(r["MAE_mediana_mM"],1.)
        z = sensibilidad(t).set_index("escenario")
        self.assertEqual(z.at["sin_trietanolamina","MAE_regla_mM"],0.)
        self.assertEqual(z.at["sin_trietanolamina","comunes"],1)
        self.assertEqual(resumen_error(t.iloc[2:])["resultado"],"sin_comparacion")
