import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from ipre.analisis_global import cobertura, ejecutar, pareadas, resumen_error, sensibilidad
from ipre.estudio import MEDIANA
from ipre.matriz import Base

class Global(unittest.TestCase):
    def test_mapa_y_recuentos_desde_los_cultivos_originales(self):
        base = Base()
        with TemporaryDirectory() as tmp:
            destino = ejecutar(base, Path(tmp), solo_caracterizar=True)
            mapa = pd.read_csv(destino / "mapa_faltantes.csv")
            cultivos = pd.read_csv(destino / "faltantes_por_cultivo.csv")
            control = pd.read_csv(destino / "control_recuentos.csv").set_index("indicador")
            reconciliacion = pd.read_csv(destino / "reconciliacion.csv")
            self.assertEqual(set(mapa.muestra), set(base.principal))
            self.assertFalse(mapa.duplicated(["muestra", "serie"]).any())
            self.assertEqual(len(mapa), len(base.principal) * mapa.serie.nunique())
            self.assertEqual(cultivos.faltantes_elegibles.sum(), mapa.elegible.sum())
            self.assertEqual(control.at["faltantes_elegibles", "calculado"], mapa.elegible.sum())
            for estado, total in mapa.clase.value_counts().items():
                self.assertEqual(reconciliacion[estado].sum(), total)
            self.assertTrue((destino / "mapa_faltantes.png").is_file())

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
        # Una abstención mantiene la celda oculta; perder su fila de referencia es un error.
        with self.assertRaisesRegex(ValueError, "inventario"):
            pareadas(a, b.iloc[:-1])

    def test_sensibilidad_celda_y_serie(self):
        t = pd.DataFrame({"serie":["tri","tri","otra"], "trietanolamina":[True,True,False],
                          "regla_mM":[101.,3.,1.], "mediana_mM":[2.,2.,2.], "comun":True,
                          "error_regla_mM":[100.,2.,0.], "error_mediana_mM":[1.,1.,1.]})
        z = sensibilidad(t).set_index("escenario")
        self.assertEqual(z.pares_excluidos.to_dict(), {"todas":0, "sin_prediccion_extrema_trietanolamina":1,
                                                        "sin_trietanolamina":2})
        self.assertEqual(z.at["sin_prediccion_extrema_trietanolamina","MAE_regla_mM"], 1.)
        self.assertEqual(z.at["sin_trietanolamina","MAE_regla_mM"], 0.)
