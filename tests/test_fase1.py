"""Pruebas del protocolo de selección; no requieren datos privados ni resultados previos."""
import itertools
import unittest

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from fase1.asociaciones import analizar_par, permutaciones
from fase1.atributos import relaciones, seleccionar
from fase1.comparar import aprender, radios_internos
from fase1.modelos import evaluar
from protocolo.diseno import escoger_companeros


class FaseUno(unittest.TestCase):
    def test_permutacion_exacta_con_empates(self):
        x=pd.Series([2.,1.,5.,4.,3.,3.])
        y=pd.Series([3.,1.,6.,2.,5.,4.])
        grupos=pd.Series(list("abcdef"))
        obs=spearmanr(x,y).statistic
        esperado=np.mean([abs(spearmanr(x,v).statistic)>=abs(obs)-1e-12 for v in itertools.permutations(y)])
        r=analizar_par(x,y,grupos,pd.Series("s",index=x.index),True)
        self.assertAlmostEqual(r["p"],esperado)
        self.assertEqual(r["sorteos"],720)
        r=analizar_par(x,y,grupos,pd.Series("s",index=x.index),False)
        self.assertTrue(np.isnan(r["p"]))
        y.iloc[:2]=np.nan
        self.assertEqual(analizar_par(x,y,grupos,grupos,True)["estado"],"pares_insuficientes")
        self.assertEqual(analizar_par(x,x*0,grupos,grupos,True)["estado"],"variable_constante")

    def test_una_perturbacion_se_mueve_entera(self):
        g=tuple("aabbccdd")
        s=tuple("12121212")
        idx,total,modo=permutaciones(g,s)
        self.assertEqual((total,modo),(24,"exacta"))
        for i in idx:
            self.assertEqual([s[k] for k in i],list(s))
            self.assertTrue(all(g[i[k]]==g[i[k+1]] for k in range(0,8,2)))

    def test_objetivo_y_companero_ocultos_no_entran_a_ningun_modelo(self):
        rng=np.random.default_rng(41)
        cols=["fum","pep","s7p","succ","a","b"]
        train=pd.DataFrame(rng.uniform(.01,2,(18,6)),columns=cols)
        train.loc[[2,4],"a"]=np.nan
        grupos=pd.Series([str(i//2) for i in range(len(train))],index=train.index)
        rel=relaciones(train,grupos)
        opciones=seleccionar(rel,"fum")
        self.assertEqual(opciones["Ponderada"],escoger_companeros(train,rel.elegibles,"fum"))
        self.assertEqual(len(opciones["S0"]),5)
        self.assertEqual(len(opciones["S4"]),3)
        self.assertNotIn("fum",opciones["S0"])
        test=pd.DataFrame([[2.,1.,.2,.3,.4,.5]],index=["nuevo"],columns=cols)
        q=pd.DataFrame(dict(objetivo=["fum"],cultivo=["nuevo"],ocultas=["fum|pep"],evento=["id"]))
        antes,_=evaluar(train,test,grupos,q,"E0")
        test.loc["nuevo",["fum","pep"]]=[300.,900.]
        despues,_=evaluar(train,test,grupos,q,"E0")
        pd.testing.assert_frame_equal(antes,despues)
        self.assertTrue(antes.query("estrategia=='S0'").pred.notna().all())

    def test_radio_insuficiente_y_seleccion_pareada(self):
        filas=[]
        for i in range(18):
            for est,p in [("Ponderada",1.),("S5",.1),("S6",0. if i%2 else np.nan)]:
                filas.append(dict(objetivo="y",metodo="Iterativo",estrategia=est,tipo="individual",
                                  grupo=f"g{i}",fold=f"E0_i{i%3}",evento=f"e{i}",pred=p,verdad=0.))
        z=pd.DataFrame(filas)
        regla=aprender(z).query("familia=='Iterativo'").iloc[0]
        self.assertEqual(regla.estrategia,"S5")
        self.assertTrue(radios_internos(z[z.grupo.isin([f"g{i}" for i in range(8)])]).radio_mM.isna().all())
        self.assertEqual(radios_internos(z).query("estrategia=='S5'").radio_mM.iloc[0],.1)
