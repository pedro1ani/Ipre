"""Verifica el estudio congelado antes de calcular una sola estimación de una ausencia real."""
import json
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path
import platform

import numpy as np
import pandas as pd

from protocolo.aplicar import comparar_descriptivos
from protocolo.datos import PRIV, RAIZ, guardar_json, huella, leer_matriz
from protocolo.validar import particiones
from .diseno import CLAVES, SALIDA, SEMILLA, entradas, guardar
from .experimentos import particion
from .trazabilidad import FIRMA, VERSION_CONTROL, comparar_decisiones
from .regla import aplicar_reglas, leer


def manifest():
    m, p, g = entradas()
    sp, _ = particiones(m, g)
    raw = [RAIZ/n for n in ("data/concentraciones_mM.db", "sources/ecoli_auditada_v3.db", "sources/ishii.xlsx",
                            "sources/mmc2.xlsx", "auditoria/homologacion_maestra.csv")]
    env = {s: version(s) for s in ("pandas", "numpy", "scipy", "scikit-learn",
                                   "openpyxl", "threadpoolctl", "matplotlib")}
    env["python"] = platform.python_version()
    dirs = [RAIZ/"fase3", RAIZ/"protocolo", RAIZ/"auditoria"]
    return dict(fuente_principal="Ishii; Gerosa se evalúa por separado", referencia_git=VERSION_CONTROL, firma_control=huella(FIRMA),
                semilla=SEMILLA, versiones=env, claves=CLAVES, orden_cultivos=list(m.index), orden_metabolitos=list(m),
                orden_proteinas=list(p), grupos=g.grupo.to_dict(), series=g.serie_familia.to_dict(),
                fuentes={str(z.relative_to(RAIZ)): huella(z) for z in raw},
                matrices={n: huella(PRIV/(n+".csv"))
                          for n in ["ishii", "ausencias", "mmc2", "auxiliares", "metadatos"]},
                codigo={str(z.relative_to(RAIZ)): huella(z) for d in dirs for z in sorted(d.glob("*.py"))},
                particiones={k: {"train": list(a), "test": list(b),
                                 "archivos": {n: huella(SALIDA/"particiones"/k/n) for n in ["consultas.csv.gz", "pred.npz", "atributos.csv.gz", "dominio.csv.gz"]}}
                             for k, (a, b) in sp.items()},
                configuracion=dict(aporte="M1 frente a M0; M6 frente a M1; si la referencia se abstiene, contraste con mediana en esa región. Solo validación interna",
                                   controles_azar="40 paneles por bloque y objetivo; pares exactamente iguales; 32/40 y sensibilidad 40/40",
                                   proteinas_comparacion="mismos cultivos y panel metabólico; proteínas medidas",
                                   min_cultivos=10, min_grupos=5, KNN_vecinos=3, top_por_bloque=3,
                                   penalizacion_OLS="n >= 3*p+1; rango completo", bayes="BayesianRidge sklearn; return_std=True",
                                   iterativo="3 rondas; tol .01; cinco acompañantes como máximo por ecuación; mediana inicial",
                                   KNN="ponderar cada columna estandarizada por 1/sqrt(tamaño de su bloque) en paneles mixtos",
                                   filtro_M6="proteínas medidas dentro del rango pareado; excluir desplazamiento |r_rb|>=0.50 con 3 grupos por lado",
                                   incertidumbre="radio 90% de máximos absolutos por grupo en predicciones internas; al menos 9 grupos",
                                   seleccion="70% cobertura de la mediana; comparaciones pareadas; 10 cultivos, 5 grupos, 2 victorias, mejora >1 SE",
                                   aplicacion="grupo de perturbación del cultivo excluido; radio <= 2 IQR; sustitución general separada",
                                   regla_nuevos_cultivos="F: aprendida en tres subdivisiones de toda la cohorte; no es una prueba externa"))


def congelar():
    m = manifest()
    for n in ("final_model_rules_internas.csv.gz", "final_imputation_rules.csv", "external_predictions.csv.gz",
              "reproduccion_control.csv", "final_model_comparison.csv", "reglas_aporte_internas.csv.gz",
              "aporte_por_objetivo.csv", "trazabilidad_piloto.csv", "control_tamano_eventos.csv.gz",
              "control_proteinas_mismos_cultivos.csv.gz"):
        m.setdefault("archivos_congelados", {})[n] = huella(SALIDA/n)
    guardar_json(SALIDA/"configuracion_congelada.json", m)


def comprobar():
    archivo = SALIDA/"configuracion_congelada.json"
    if not archivo.exists():
        raise ValueError("Falta el estudio congelado. Primero ejecute python -m fase3 estudiar.")
    viejo = json.loads(archivo.read_text(encoding="utf-8"))
    firmado = viejo.pop("archivos_congelados")
    if manifest() != viejo or any(huella(SALIDA/n) != v for n, v in firmado.items()):
        raise ValueError(
            "Cambió el estudio, los datos o el entorno. Repita la validación antes de imputar.")


def registrar_atributos(z, plan, completa):
    """Distinguir el panel elegido de las variables visibles en ese cultivo."""
    z["atributos_seleccionados"] = ""
    z["atributos_observados_cultivo"] = ""
    z["n_proteinas_observadas"] = 0
    for i, r in z[z.estado.eq("estimacion_con_soporte")].iterrows():
        cfg, metodo = r.clave.split("/")
        a = plan.loc[(r.objetivo, cfg)]
        lista = a.atributos_bayes if metodo == "Bayes" else "|".join(
            filter(None, [a.metabolitos, a.proteinas]))
        nombres = [c for c in lista.split("|") if c]
        med = [c for c in nombres if c not in r.ocultas.split(
            "|") and pd.notna(completa.at[r.cultivo, c])]
        z.loc[i, ["atributos_seleccionados", "atributos_observados_cultivo", "n_proteinas_observadas"]] = [
            lista, "|".join(med), sum(c.startswith("prot:") for c in med)]
    return z


def imputar(procesos):
    comprobar()
    m, p, g = entradas()
    ausencia = leer_matriz("ausencias")
    _, ext = particiones(m, g)
    reglas = pd.read_csv(SALIDA/"final_imputation_rules.csv", float_precision="round_trip")
    tareas = [(k, a, b, True) for k, (a, b) in ext.items() if k.startswith("E")]
    with ProcessPoolExecutor(procesos) as pool:
        list(pool.map(particion, tareas))
    aportes = pd.read_csv(SALIDA/"reglas_aporte_internas.csv.gz", float_precision="round_trip")
    medidas = pd.concat([m, p], axis=1)
    partes, controles = [], []
    for k, tr, te, _ in tareas:
        q, pred, mot, sd = leer(k, real=True)
        candidatas = reglas[reglas.fold.eq(k)]
        control = aplicar_reglas(q, pred, mot, sd, candidatas, ausencia)
        z = aplicar_reglas(q, pred, mot, sd, candidatas, ausencia, aportes[aportes.fold.eq(k)])
        plan = pd.read_csv(SALIDA/"aplicacion"/k/"atributos.csv.gz", keep_default_na=False)
        plan = plan.set_index(["objetivo", "config"])
        controles.append(registrar_atributos(control, plan, medidas))
        registrar_atributos(z, plan, medidas)
        partes.append(z)
    t = pd.concat(partes, ignore_index=True).sort_values(["cultivo", "objetivo"])
    huecos = m.isna().stack()
    assert len(t) == huecos.sum() and set(zip(t.cultivo, t.objetivo)) == set(huecos[huecos].index)
    acept = t.pred.notna()
    assert np.array_equal(acept, t.lo90.notna() & t.hi90.notna()) and t.loc[acept, "pred"].ge(0).all()
    comparar_decisiones(pd.concat(controles, ignore_index=True), t)
    guardar(t, "final_imputations.csv")
    guardar(t[~acept], "final_abstentions.csv")
    u = t[["cultivo", "objetivo", "fold", "clave", "estado",
           "motivo", "pred", "sd", "lo90", "hi90", "IQR_train"]].copy()
    u["amplitud90_mM"] = u.hi90-u.lo90
    u["lo90_bayes"] = np.maximum(0, u.pred-1.6448536269514722*u.sd)
    u["hi90_bayes"] = u.pred+1.6448536269514722*u.sd
    guardar(u, "final_uncertainty.csv")
    final = m.copy()
    for r in t[acept].itertuples():
        final.at[r.cultivo, r.objetivo] = r.pred
    pd.testing.assert_frame_equal(final.where(m.notna()), m)
    assert final.isna().sum().sum() == (~acept).sum()
    guardar(final.rename_axis("cultivo").reset_index(), "matriz_final_mM.csv")
    guardar(m.rename_axis("cultivo").reset_index(), "matriz_observada_mM.csv")
    con_soporte = m.copy()
    for r in t[t.estado.eq("estimacion_con_soporte")].itertuples():
        con_soporte.at[r.cultivo, r.objetivo] = r.pred
    d = comparar_descriptivos(m, {"protocolo": final, "solo_soporte": con_soporte})
    guardar(d, "estadisticos_antes_despues.csv")
    return t
