"""Aceptación desde las fuentes, en directorios vacíos: seis perfiles y dos casos límite."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from ipre.__main__ import estudiar, preparar
from ipre.estudio import MEDIANA
from ipre.matriz import AUX, BD, Base


class ProtocoloIndividual(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base = Base()

    def test_seis_perfiles_desde_sqlite(self):
        firmas = {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in [BD,AUX]}
        casos = ["comun:fum", "comun:pep", "comun:succ", "comun:cAMP", "comun:akg", "comun:nadh"]
        with tempfile.TemporaryDirectory() as temp:
            primer_archivo = None
            for y in casos:
                with self.subTest(objetivo=y):
                    p = estudiar(y, base=self.base, salida=temp)
                    v = pd.read_csv(p/"validacion.csv", index_col="muestra")
                    real = self.base.fisica.loc[self.base.principal,y].dropna()
                    real = real[real>0]
                    self.assertEqual(set(v.index), set(real.index))
                    np.testing.assert_allclose(v.verdad_mM, real.loc[v.index])
                    self.assertEqual(v.groupby("grupo").bloque.nunique().max(),1)
                    j = json.loads((p/"metodologia_seleccionada.json").read_text())
                    self.assertEqual(j["objetivo"],y)
                    self.assertEqual(v.pred_mM.count(),j["evaluacion_externa"]["n"])
                    if j["evaluacion_externa"]["n"]:
                        self.assertAlmostEqual((v.pred_mM-v.verdad_mM).abs().mean(),j["evaluacion_externa"]["MAE_mM"])
                        e=v.dropna(subset=["pred_mM"])
                        self.assertAlmostEqual(e.verdad_mM.between(e.inferior_mM,e.superior_mM).mean(),
                                               j["evaluacion_externa"]["cobertura_intervalo"])
                    t = pd.read_csv(p/"serie_final.csv",index_col="muestra")
                    self.assertEqual(set(t.objetivo),{y})
                    orig = self.base.fisica[y].dropna()
                    np.testing.assert_allclose(t.loc[orig.index,"final_mM"],orig)
                    a=t[t.pred_mM.notna()]
                    self.assertTrue(a.candidata.all() and a.observado_mM.isna().all())
                    self.assertTrue(a.registro.notna().all() and a.celda.notna().all())
                    np.testing.assert_allclose(np.exp(a.pred_z*a.escala_log+a.media_log),a.pred_mM)
                    self.assertTrue(a.pred_mM.between(a.inferior_mM,a.superior_mM).all())
                    self.assertEqual(a.estado.eq("estimacion_especifica").sum(),j["aplicacion"]["especificas"])
                    self.assertEqual(a.estado.eq("sustitucion_general").sum(),j["aplicacion"]["generales"])
                    self.assertTrue(t.loc[t.estado.eq("abstencion"),"motivo"].notna().all())
                    diag=pd.read_csv(p/"predicciones_configuraciones.csv.gz")
                    self.assertFalse(diag.duplicated(["id","muestra"]).any())
                    self.assertEqual(set(diag[diag.id.eq(MEDIANA.id)].muestra),set(real.index))
                    if primer_archivo is None:
                        primer_archivo=p/"validacion.csv"
                        contenido=primer_archivo.read_bytes()
                    else:
                        self.assertEqual(primer_archivo.read_bytes(),contenido)
            self.assertEqual(len(list((Path(temp)/"objetivos").iterdir())),len(casos))
            # Una segunda ejecución no aprovecha valores rellenados en la primera.
            r=estudiar(casos[0],base=self.base,salida=temp)
            self.assertEqual((r/"validacion.csv").read_bytes(),contenido)
        self.assertEqual(firmas,{p:hashlib.sha256(p.read_bytes()).hexdigest() for p in firmas})

    def test_exclusiva_gerosa_y_serie_sin_mediciones(self):
        with tempfile.TemporaryDirectory() as d:
            for y in ["MMC2:mal-L","ISHII:metabolites:10"]:
                p=estudiar(y,base=self.base,salida=d)
                s=json.loads((p/"metodologia_seleccionada.json").read_text())
                self.assertEqual(s["jerarquia"],[])
                self.assertEqual(s["evaluacion_externa"]["intentos"],0)
                self.assertTrue(pd.read_csv(p/"imputaciones.csv").empty)
                self.assertTrue((p/"informe.md").is_file())

    def test_preparacion_conserva_matriz_y_procedencia(self):
        with tempfile.TemporaryDirectory() as d:
            p=preparar(self.base,Path(d))
            x=pd.read_csv(p/"matriz_comparable.csv.gz",index_col=0)
            np.testing.assert_allclose(x,self.base.fisica,equal_nan=True)
            mask=pd.read_csv(p/"mascara.csv.gz",index_col=0)
            self.assertEqual(set(mask.columns),set(x.columns))
            self.assertFalse(mask.isna().any().any())
            self.assertEqual(mask.at["KO04","comun:fum"],"not_detected_unspecified")
            self.assertEqual(mask.at["KO04","MMC2:mal-L"],"fuera_diseno_fuente")
            dic=pd.read_csv(p/"diccionario.csv")
            self.assertFalse(dic.variable.duplicated().any())
            self.assertEqual(set(dic.serie_modelo),set(x.columns))
