"""Aceptación desde las fuentes, en directorios vacíos: seis perfiles y dos casos límite."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from ipre.__main__ import estudiar, preparar
from ipre.estudio import MEDIANA
from ipre.matriz import AUX, BD, Base
from ipre.seleccion import parear


class ProtocoloIndividual(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base = Base()

    def test_seis_perfiles_desde_sqlite(self):
        firmas = {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in [BD,AUX]}
        casos = ["comun:fum", "comun:pep", "comun:succ", "comun:cAMP", "comun:akg", "comun:nadh"]
        with tempfile.TemporaryDirectory() as temp:
            primer_archivo = None
            contenido = None
            resumenes = []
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
                    e=v.dropna(subset=["sigma_z"])
                    self.assertEqual(len(e), j["evaluacion_externa"]["n_intervalos"])
                    if len(e):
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
                    bayes = a[a.metodo.eq("iterativo")]
                    self.assertTrue((bayes.inferior_mM > 0).all())
                    self.assertTrue(bayes.pred_mM.between(bayes.inferior_mM,bayes.superior_mM).all())
                    self.assertEqual(a.sigma_z.count(), len(bayes))
                    self.assertTrue(a.loc[a.metodo.ne("iterativo"), ["sigma_z","sigma_log","inferior_mM","superior_mM"]].isna().all().all())
                    self.assertEqual(a.estado.eq("estimacion_especifica").sum(),j["aplicacion"]["especificas"])
                    self.assertEqual(a.estado.eq("sustitucion_general").sum(),j["aplicacion"]["generales"])
                    self.assertTrue(t.loc[t.estado.eq("abstencion"),"motivo"].notna().all())
                    diag=pd.read_csv(p/"predicciones_configuraciones.csv.gz")
                    self.assertFalse(diag.duplicated(["id","muestra"]).any())
                    self.assertEqual(set(diag[diag.id.eq(MEDIANA.id)].muestra),set(real.index))
                    estrategias = pd.read_csv(p/"validacion_protocolos.csv")
                    eventos = estrategias.groupby("protocolo")[["muestra","grupo","bloque","verdad_mM"]]
                    for _, g in eventos:
                        pd.testing.assert_frame_equal(g.set_index("muestra").sort_index(),
                            v[["grupo","bloque","verdad_mM"]].sort_index())
                    res = pd.read_csv(p/"comparacion_protocolos.csv")
                    par = pd.read_csv(p/"efecto_tolerancia.csv")
                    self.assertEqual(set(res.protocolo), {"original","menor_mae","tolerancia_5"})
                    self.assertTrue((res.especificas+res.generales+res.pendientes == 30-res.observadas).all())
                    for _, fila in par.iterrows():
                        pred = estrategias.pivot(index="muestra",columns="protocolo",values="pred_mM")
                        exclusivas = pred[fila.alternativa].notna() & pred[fila.referencia].isna()
                        self.assertEqual(exclusivas.sum(), fila.n_adicionales)
                        if exclusivas.any():
                            error = (pred.loc[exclusivas,fila.alternativa]-real.reindex(pred.index[exclusivas])).abs()
                            self.assertAlmostEqual(error.mean(), fila.MAE_adicional_mM)
                    reglas = pd.read_csv(p/"seleccion_interna_final.csv")
                    self.assertTrue(reglas.loc[reglas.orden_tolerancia_5.notna(),"cumple_5"].eq(True).all())
                    self.assertIn("Qué cambió por el margen", (p/"informe.md").read_text(encoding="utf-8"))
                    for fig in ["error_y_cobertura","aporte_incremental","antes_y_despues","validacion_e_imputacion"]:
                        self.assertEqual((p/"figuras"/(fig+".png")).read_bytes()[:8], bytes.fromhex("89504e470d0a1a0a"))
                    aplicacion = pd.read_csv(p/"aplicacion_protocolos.csv")
                    mw = pd.read_csv(p/"mannwhitney.csv").query("contraste == 'Ishii'")
                    for idx, fila in res.iterrows():
                        g = aplicacion[aplicacion.protocolo.eq(fila.protocolo)]
                        usadas = sorted({c for valor in g.atributos.dropna() for c in json.loads(valor)})
                        res.at[idx, "predictores_aplicados"] = "|".join(usadas)
                        res.at[idx, "MW_Ishii_evaluables"] = mw.p.notna().sum()
                        res.at[idx, "MW_Ishii_q_menor_005"] = mw.q_BH.lt(.05).sum()
                        res.at[idx, "MW_aplicados_evaluables"] = mw.loc[mw.predictor.isin(usadas), "p"].notna().sum()
                        res.at[idx, "MW_aplicados_q_menor_005"] = mw.loc[mw.predictor.isin(usadas), "q_BH"].lt(.05).sum()
                        res.at[idx, "especificas_fuera_rango"] = g.n_fuera_rango.gt(0).sum()
                        res.at[idx, "especificas_fuera_q10_q90"] = g.n_fuera_q10_q90.gt(0).sum()
                    self.assertFalse(any(c in reglas for c in ("pasa_radio","radio90_mM","pasa_calibracion")))
                    self.assertTrue(v.loc[~v.configuracion.str.contains("/iterativo/",na=False),
                                          "dentro_intervalo"].isna().all())
                    for nombre, mensaje in j["figuras_diagnostico"].items():
                        ruta = p/"figuras"/(nombre+".png")
                        self.assertTrue(ruta.exists() or mensaje)
                        if ruta.exists():
                            self.assertEqual(ruta.read_bytes()[:8], bytes.fromhex("89504e470d0a1a0a"))
                    if os.environ.get("IPRE_CONTROL"):
                        control = Path(os.environ["IPRE_CONTROL"]).resolve()
                        subprocess.run([sys.executable, "-m","ipre",y], cwd=control,check=True,
                                       stdout=subprocess.DEVNULL)
                        anterior = control/"resultados"/"objetivos"/p.name
                        # Todas las predicciones puntuales de configuraciones fijas deben coincidir.
                        indices = ["id", "muestra"]
                        campos = ["grupo","bloque","verdad_mM","pred_mM"]
                        old_diag = pd.read_csv(anterior/"predicciones_configuraciones.csv.gz")
                        pd.testing.assert_frame_equal(old_diag.set_index(indices)[campos].sort_index(),
                                                      diag.set_index(indices)[campos].sort_index(),
                                                      check_dtype=False,rtol=1e-10,atol=1e-12)
                        old = pd.read_csv(anterior/"validacion_protocolos.csv")
                        old_apl = pd.read_csv(anterior/"aplicacion_protocolos.csv")
                        old_res = pd.read_csv(anterior/"comparacion_protocolos.csv").set_index("protocolo")
                        old_reglas = pd.read_csv(anterior/"seleccion_interna_final.csv").set_index("id")
                        for idx, fila in res.iterrows():
                            nombre = fila.protocolo
                            actual = estrategias[estrategias.protocolo.eq(nombre)].set_index("muestra")
                            anterior_v = old[old.protocolo.eq(nombre)].set_index("muestra")
                            pares = parear(actual.assign(anterior=anterior_v.pred_mM), "pred_mM", "anterior")
                            for col in ["n_comunes","delta_MAE_mM","MAE_alt_mM","MAE_ref_mM","n_adicionales","MAE_adicional_mM"]:
                                res.at[idx, col+"_vs_fbd134e"] = pares[col]
                            for col in ["n","MAE_mM","RMSE_mM","sesgo_mM","R2_mM","especificas","generales","pendientes","jerarquia"]:
                                res.at[idx, col+"_fbd134e"] = old_res.at[nombre, col]
                            orig = old_apl[old_apl.protocolo.eq(nombre)].set_index("muestra")
                            nueva = aplicacion[aplicacion.protocolo.eq(nombre)].set_index("muestra")
                            altas = nueva[nueva.pred_mM.notna() & orig.pred_mM.isna()]
                            motivo = "motivo_original" if nombre == "original" else "motivo_base"
                            motivos = altas.configuracion.map(old_reglas[motivo]).value_counts().to_dict()
                            res.at[idx, "altas_vs_fbd134e"] = len(altas)
                            res.at[idx, "altas_fuera_rango_vs_fbd134e"] = altas.n_fuera_rango.gt(0).sum()
                            res.at[idx, "motivo_previo_config_altas"] = json.dumps(motivos, ensure_ascii=False)
                    # El resumen de verificación solo contiene cifras agregadas por serie y estrategia.
                    efecto=par[par.referencia.eq("menor_mae")].set_index("alternativa")
                    for col in ["n_comunes","delta_MAE_pct","n_adicionales","MAE_adicional_mM",
                                "delta_reales","delta_especificas","ganancia_cobertura_pp"]:
                        res[col+"_vs_menor"]=res.protocolo.map(efecto[col])
                    resumenes.append(res)
                    if os.environ.get("IPRE_RESULTADOS_VERIFICACION"):
                        salida = Path(os.environ["IPRE_RESULTADOS_VERIFICACION"])/p.name
                        shutil.copytree(p, salida, dirs_exist_ok=True)
                    if primer_archivo is None:
                        primer_archivo=p/"validacion.csv"
                        contenido=primer_archivo.read_bytes()
                    else:
                        self.assertEqual(primer_archivo.read_bytes(),contenido)
            self.assertEqual(len(list((Path(temp)/"objetivos").iterdir())),len(casos))
            # Una segunda ejecución no aprovecha valores rellenados en la primera.
            if contenido is not None:
                r = estudiar(casos[0], base=self.base, salida=temp)
                self.assertEqual((r/"validacion.csv").read_bytes(), contenido)
        if os.environ.get("IPRE_TABLA_VERIFICACION"):
            pd.concat(resumenes, ignore_index=True).to_csv(os.environ["IPRE_TABLA_VERIFICACION"], index=False)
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
                self.assertFalse((p/"figuras"/"incertidumbre_individual.png").exists())
                self.assertFalse((p/"figuras"/"incertidumbre_y_error.png").exists())
                self.assertIsNone(s["evaluacion_externa"]["cobertura_intervalo"])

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
