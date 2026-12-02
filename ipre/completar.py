"""Aplicación por cultivo. La matriz original es de solo lectura para este módulo."""
import json

import numpy as np
import pandas as pd

from .estudio import POR_ID
from .matriz import identidad
from .seleccion import aplicar


def disponibilidad(base, y):
    m = base.meta[["dataset_id", "cohorte", "cultivo", "carbono", "grupo",
                   "source_sample_label", "dilution_rate_h_inv"]].copy()
    t = base.traza[base.traza.serie_modelo.eq(y)].set_index("muestra")
    m = m.join(t[["estado", "comparable", "registro", "hoja", "celda", "variable", "protocolo"]])
    m["estado"] = m.estado.fillna("fuera_del_diseno")
    m = m.rename(columns={"comparable": "observado_mM", "estado": "codigo_original"})
    m["candidata"] = (m.cohorte.eq("Ishii_principal") & m.codigo_original.eq("not_detected_unspecified")
                      & base.fisica.loc[base.principal, y].gt(0).any())
    return m.rename_axis("muestra")


def completar(base, y, plan, ajuste, muestras):
    t = muestras.copy()
    t["objetivo"] = y
    t["final_mM"] = t.observado_mM
    t["estado"] = "abstencion"
    t.loc[t.observado_mM.notna(), "estado"] = "experimental"
    t["motivo"] = np.select(
        [t.observado_mM.notna(), ~t.cohorte.eq("Ishii_principal"), ~t.candidata],
        ["medicion_original", "fuera_de_la_cohorte_validada", "ausencia_no_autorizada_o_sin_positivos"],
        default="sin_regla_admisible" if not plan else "sin_opcion_aplicable")
    t["identidad"] = identidad(base, y)
    ambiguo = t.identidad.eq("requiere_revision").all()
    if ambiguo:
        t.loc[t.candidata, "motivo"] = "identidad_analitica_pendiente"
    ids = t.index[t.candidata & (not ambiguo)]
    aplicaciones = aplicar(plan, ajuste, ids)
    for c in aplicaciones:
        t[c] = aplicaciones[c].reindex(t.index)
    t["atributos_disponibles"] = "{}"
    t["intentos"] = pd.Series(index=t.index, dtype="object")
    t["atributos"] = pd.Series(index=t.index, dtype="object")
    for col in ["fuente_entrenamiento", "metodo", "panel", "advertencia"]:
        t[col] = pd.Series(index=t.index, dtype="object")
    for col in ["pred_z", "media_log", "escala_log", "n_entrenamiento", "grupos_calibracion",
                "donantes_con_solapamiento", "distancia_vecino_k", "atributos_compartidos_max"]:
        t[col] = np.nan
    parametros = {r["id"]: r for r in plan}
    med = t.loc[base.principal, "observado_mM"].dropna()
    for i in ids:
        clave = t.at[i, "configuracion"]
        intentos, observados = [], {}
        for r in plan:
            c = r["id"]
            f = ajuste.fichas.get(c, {})
            cols = f.get("atributos", [])
            observados.update({v: float(base.fisica.at[i, v]) for v in cols if pd.notna(base.x.at[i, v])})
            intentos.append({"opcion": c, "atributos": cols,
                             "resultado": "aplicada" if c == clave else
                             f.get("motivo", "sin_donantes_o_predictores_medidos")})
            if c == clave:
                break
        t.at[i, "intentos"] = json.dumps(intentos, ensure_ascii=False)
        t.at[i, "atributos_disponibles"] = json.dumps(observados, ensure_ascii=False)
        if pd.isna(clave):
            continue
        op, ficha = POR_ID[clave], ajuste.fichas[clave]
        pred = t.at[i, "pred_mM"]
        t.at[i, "final_mM"] = pred
        t.at[i, "estado"] = "estimacion_especifica" if op.p else "sustitucion_general"
        t.at[i, "motivo"] = "predictores_medidos_y_regla_validada" if op.p else "mediana_validada_sin_predictores"
        t.at[i, "atributos"] = json.dumps(ficha["atributos"])
        t.loc[i, ["fuente_entrenamiento", "metodo", "panel"]] = [op.fuente, op.metodo, op.panel]
        t.loc[i, ["media_log", "escala_log", "pred_z"]] = [ficha["media_log"], ficha["escala_log"],
            (np.log(pred)-ficha["media_log"])/ficha["escala_log"]]
        t.at[i, "n_entrenamiento"] = ficha["n"]
        t.at[i, "grupos_calibracion"] = parametros[clave]["grupos"]
        if clave in ajuste.soporte:
            for k, v in ajuste.soporte[clave].loc[i].items():
                t.at[i, k] = v
        if pred < med.min() or pred > med.max():
            t.at[i, "advertencia"] = "fuera_del_rango_observado_Ishii"
    conocidas = t.observado_mM.notna()
    if not t.loc[conocidas, "final_mM"].equals(t.loc[conocidas, "observado_mM"]):
        raise ValueError("Se alteró una medición experimental")
    if (t.pred_mM.notna() & (~t.candidata | conocidas)).any():
        raise ValueError("Predicción asignada a una celda no autorizada")
    return t
