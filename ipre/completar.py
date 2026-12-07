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


def soporte_cultivo(base, y, muestra, op, atributos, *, entrenamiento_ishii=None):
    """Soporte de los donantes del ajuste final o del bloque de entrenamiento indicado."""
    ishii = base.principal if entrenamiento_ishii is None else entrenamiento_ishii
    ids = ishii if op.fuente == "A" else ishii.append(base.gerosa)
    ids = ids[base.x.loc[ids, y].notna()]
    medidos = base.x.loc[ids, atributos].notna()
    visibles = base.x.loc[muestra, atributos].notna()
    comunes = medidos.loc[:, visibles].sum(axis=1)
    compatibles = comunes.gt(0) if op.metodo == "knn" else medidos.all(axis=1) & visibles.all()
    donantes = ids[compatibles]
    por_predictor = {}
    for c in atributos:
        valores = base.fisica.loc[donantes, c].where(medidos.loc[donantes, c]).dropna()
        v = float(base.fisica.at[muestra, c]) if visibles[c] else None
        datos = dict(valor=v, n_donantes=len(valores))
        if len(valores):
            minimo, q10, q90, maximo = valores.quantile([0, .1, .9, 1]).tolist()
            datos.update(minimo=minimo, q10=q10, q90=q90, maximo=maximo)
            if v is not None:
                datos.update(en_rango=minimo <= v <= maximo, en_q10_q90=q10 <= v <= q90)
        por_predictor[c] = datos
    return dict(por_predictor=por_predictor, donantes_con_solapamiento=int(compatibles.sum()),
                atributos_compartidos_max=int(comunes.loc[compatibles].max()) if compatibles.any() else 0)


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
    t["soporte_predictores"] = "{}"
    t["intentos"] = pd.Series(index=t.index, dtype="object")
    t["atributos"] = pd.Series(index=t.index, dtype="object")
    for col in ["fuente_entrenamiento", "metodo", "panel", "advertencia"]:
        t[col] = pd.Series(index=t.index, dtype="object")
    for col in ["media_log", "escala_log", "n_entrenamiento",
                "donantes_con_solapamiento", "distancia_vecino_k", "atributos_compartidos_max",
                "n_fuera_rango", "n_fuera_q10_q90"]:
        t[col] = np.nan
    med = t.loc[base.principal, "observado_mM"].dropna()
    for i in ids:
        clave = t.at[i, "configuracion"]
        intentos, observados = [], {}
        for r in plan:
            c = r["id"]
            f = ajuste.fichas.get(c, {})
            cols = f.get("atributos", [])
            observados.update({v: float(base.fisica.at[i, v]) for v in cols if pd.notna(base.x.at[i, v])})
            respaldo = soporte_cultivo(base, y, i, POR_ID[c], cols) if cols else {}
            intentos.append({"opcion": c, "atributos": cols, "soporte": respaldo,
                             "resultado": "aplicada" if c == clave else
                             f.get("motivo", "sin_donantes_o_predictores_medidos")})
            if c == clave:
                if respaldo:
                    detalle = respaldo["por_predictor"]
                    t.at[i, "soporte_predictores"] = json.dumps(detalle, ensure_ascii=False)
                    t.at[i, "donantes_con_solapamiento"] = respaldo["donantes_con_solapamiento"]
                    t.at[i, "atributos_compartidos_max"] = respaldo["atributos_compartidos_max"]
                    t.at[i, "n_fuera_rango"] = sum(v.get("en_rango") is False for v in detalle.values())
                    t.at[i, "n_fuera_q10_q90"] = sum(v.get("en_q10_q90") is False for v in detalle.values())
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
        t.loc[i, ["media_log", "escala_log"]] = [ficha["media_log"], ficha["escala_log"]]
        if pd.isna(t.at[i, "pred_z"]):
            t.at[i, "pred_z"] = (np.log(pred)-ficha["media_log"])/ficha["escala_log"]
        t.at[i, "n_entrenamiento"] = ficha["n"]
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
