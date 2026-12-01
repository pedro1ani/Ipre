import unittest

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ipre.asociaciones import rho_y_pares
from ipre.estudio import particiones, aplicar, seleccionar
from ipre.regresiones import ajustar


class Estudio(unittest.TestCase):
    def test_rangos_en_la_interseccion(self):
        x=pd.DataFrame({"a":[3,1,np.nan,2,9,2],"b":[1,2,3,1,np.nan,8]})
        r,n=rho_y_pares(x)
        a=x.dropna()
        self.assertEqual(n[0,1],4)
        self.assertAlmostEqual(r.iloc[0,1],spearmanr(a.a,a.b).statistic)
        self.assertAlmostEqual(r.iloc[0,1],rho_y_pares(np.log(x))[0].iloc[0,1])

    def test_sin_fuga_ni_extrapolacion_de_atributos_faltantes(self):
        g=pd.Series(["WT","WT","a","b","c","d"])
        for tr,te in particiones(g.index,g,3):
            self.assertFalse(set(g[tr]) & set(g[te]))
        x=np.arange(8.)[:,None]
        pred,d=ajustar(x,1+2*x[:,0],np.array([[8.],[np.nan]]),0,1)
        self.assertAlmostEqual(pred[0],17)
        self.assertTrue(np.isnan(pred[1]))
        self.assertIsNone(ajustar(np.hstack([x,x]),x[:,0],np.ones((1,2)),0,1))
        self.assertAlmostEqual(d["factor_media"],1)

    def test_intervalo_insuficiente_abstencion(self):
        t=pd.DataFrame(dict(objetivo=["x"]*6,mediana=[1.]*6,verdad=[1.]*6,
                            grupo=list("abcdef"),interno=[0,0,1,1,2,2]))
        reglas=seleccionar(t)
        self.assertTrue(reglas.empty)
        self.assertTrue(aplicar(t,reglas,{"x":1.}).regla.isna().all())
