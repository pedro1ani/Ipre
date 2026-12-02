import unittest

import numpy as np
import pandas as pd

from ipre.seleccion import (TOLERANCIA_MAE, cambio_relativo, comparar_admisibles,
                            dentro, elegir_jerarquia, parear, seleccionar_tres)


class Tolerancia(unittest.TestCase):
    def test_borde_5_y_referencia_indefinida(self):
        self.assertTrue(dentro(1.05, 1., "relativa", TOLERANCIA_MAE))
        self.assertFalse(dentro(1.050001, 1., "relativa", TOLERANCIA_MAE))
        for ref in [0.,1e-14]:
            porc, caso=cambio_relativo(ref, ref, [1.])
            self.assertTrue(np.isnan(porc))
            self.assertTrue(dentro(ref,ref,caso,.05))
            self.assertFalse(dentro(ref+1e-16,ref,caso,.05))

    def test_gana_cobertura_solo_en_banda_y_sin_ocultar_los_errores_nuevos(self):
        a,b,c="A/C1/ols/1","A/C1/knn/1/k3","A/C1/knn/1/k5"
        t=pd.DataFrame({"verdad_mM":10., "grupo":list("abcdefghijkl"),"bloque":np.arange(12)%3,
                        a:[11.]*10+[np.nan]*2, b:[11.04]*10+[15.]*2,c:[11.06]*12})
        h=pd.DataFrame({a:[np.nan,np.nan],b:[4.,5.],c:[4.,5.]})
        filas=[dict(id=key,p=1,n=t[key].count(),radio90_mM=1.,SD_MAE_grupos_mM=.2,
                    estabilidad_atributos=1.) for key in (a,b,c)]
        ref=comparar_admisibles(t,filas)
        self.assertEqual(ref["id"],a)
        con_margen = [r["id"] for r in elegir_jerarquia(t, h, filas, ref, .05)]
        sin_margen = [r["id"] for r in elegir_jerarquia(t, h, filas, ref, 0)]
        # El respaldo cubre ambos huecos y conserva el modelo preciso donde este responde.
        self.assertEqual(con_margen, [a, b])
        self.assertEqual(sin_margen, [a])
        self.assertEqual(h[con_margen].notna().any(axis=1).sum(), 2)
        self.assertEqual(h[sin_margen].notna().any(axis=1).sum(), 0)
        self.assertFalse(filas[2]["cumple_5"])
        d=parear(t,b,a)
        self.assertEqual((d["n_comunes"],d["n_adicionales"]),(10,2))
        self.assertAlmostEqual(d["delta_MAE_pct"],4.)
        self.assertAlmostEqual(d["MAE_adicional_mM"],5.)

    def test_solape_escaso_no_compite_y_mediana_no_cuenta_como_especifica(self):
        a,b,m="A/C1/ols/1","A/C1/knn/1/k3","A/C0/mediana/0"
        t=pd.DataFrame({"verdad_mM":10., "grupo":list("abcdefghijklmnopqrst"),
                        "bloque":np.arange(20)%3, a:[11.]*12+[np.nan]*8,
                        b:[np.nan]*12+[10.1]*8,m:[11.02]*20})
        filas=[dict(id=k,p=int(k!=m),n=t[k].count(),radio90_mM=1.,SD_MAE_grupos_mM=.05,
                    estabilidad_atributos=1.) for k in (a,b,m)]
        ref=comparar_admisibles(t,filas)
        self.assertFalse(filas[1]["cumple_5"])
        h=pd.DataFrame({a:[2.,np.nan],b:[np.nan]*2,m:[2.,2.]})
        p=elegir_jerarquia(t,h,filas,ref,.05)
        self.assertEqual([r["id"] for r in p],[a,m])

    def test_dos_modelos_en_banda_pueden_formar_una_jerarquia_fuera_de_banda(self):
        a,b,c="A/C1/ols/1","A/C1/knn/1/k3","A/C1/knn/1/k5"
        t=pd.DataFrame({"verdad_mM":10., "grupo":list("abcdefghijklm"),"bloque":np.arange(13)%3,
                        a:[11.]*13, b:[11.02]*10+[np.nan]*3,c:[11.001]*10+[11.2]*3})
        h=pd.DataFrame({a:[np.nan]*2,b:[3.,np.nan],c:[np.nan,4.]})
        filas=[dict(id=k,p=1,n=t[k].count(),radio90_mM=1.,SD_MAE_grupos_mM=.1,
                    estabilidad_atributos=1.) for k in (a,b,c)]
        ref=comparar_admisibles(t,filas)
        self.assertTrue(all(r["cumple_5"] for r in filas))
        plan=elegir_jerarquia(t,h,filas,ref,.05)
        self.assertNotEqual([r["id"] for r in plan], [b,c])
        from ipre.seleccion import contrastar_jerarquia
        par=contrastar_jerarquia(plan,t,ref["id"])
        self.assertLessEqual(par["MAE_alt_mM"],1.05*par["MAE_ref_mM"])

    def test_seleccion_independiente_de_verdad_y_disponibilidad_externas(self):
        from ipre.matriz import Base
        from ipre.estudio import particiones
        b=Base(); y="comun:fum"
        tr,te=next(particiones(b.principal,b.meta.grupo,5))
        planes,reglas,_=seleccionar_tres(b,y,tr)
        b.x.loc[te,:]=np.nan
        b.fisica.loc[te,y]=1e20
        b.traza.loc[b.traza.muestra.isin(te),"estado"]="fuera_del_diseno"
        otra,tabla,_=seleccionar_tres(b,y,tr)
        pd.testing.assert_frame_equal(reglas,tabla)
        self.assertEqual({k:[r["id"] for r in v] for k,v in planes.items()},
                         {k:[r["id"] for r in v] for k,v in otra.items()})
