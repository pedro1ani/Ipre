"""Reproduce el control fijado y sigue una medición desde SQLite hasta su decisión."""
import hashlib
import json
import sqlite3

import numpy as np
import pandas as pd

from protocolo.datos import PRIV, RAIZ, huella
from .diseno import SALIDA, guardar
from .metricas import FINAL

VERSION_CONTROL = "665e4ac41f5492a1a7138e144c296e5f9b821874"
FIRMA = RAIZ / "docs" / "control_665e4ac.json"
CLAVES_CELDA = ["cultivo", "objetivo"]
CATEGORIAS = ["fold", "evento", "ocultas", "perfil", "grupo", "clave", "estado", "motivo",
              "alternativas_rechazadas", "perfil_regla", "ausencia_original"]
NUMEROS = ["IQR_train", "pred", "sd", "lo90", "hi90"]


def firma_decisiones(tabla):
    orden = tabla.sort_values(CLAVES_CELDA)
    if orden.duplicated(CLAVES_CELDA).any():
        raise ValueError("Hay más de una decisión para la misma casilla.")
    partes = {}
    for nombre, cols in [("identidad_metodo_y_motivo", CATEGORIAS), ("magnitudes_mM", NUMEROS)]:
        datos = orden[CLAVES_CELDA + cols].to_csv(index=False, na_rep="", float_format="%.10f",
                                                  lineterminator="\n").encode("utf-8")
        partes[nombre] = hashlib.sha256(datos).hexdigest()
    return partes


def verificar_particiones():
    control = json.loads(FIRMA.read_text())
    for k, esperado in control["particiones"].items():
        for nombre, sha in esperado.items():
            if huella(SALIDA/"particiones"/k/nombre) != sha:
                raise ValueError(f"El control no reproduce {k}/{nombre}. Use las versiones fijadas.")
    for nombre, sha in control["matrices"].items():
        if huella(PRIV/(nombre+".csv")) != sha:
            raise ValueError(f"No coincide la matriz del control: {nombre}.")


def comparar_decisiones(control, actual):
    pin = json.loads(FIRMA.read_text())
    if firma_decisiones(control) != pin["decisiones"]:
        raise ValueError("El protocolo de control no reproduce las decisiones del commit 665e4ac.")
    guardar(control, "decisiones_control_665e4ac.csv")
    orden = CLAVES_CELDA + ["fold", "evento"]
    cols = ["estado", "clave", "motivo", "pred", "lo90", "hi90"]
    datos = ["perfil_regla", "alternativas_rechazadas", "atributos_seleccionados", "atributos_observados_cultivo"]
    z = actual.merge(control[orden+cols+datos], on=orden, suffixes=("", "_control"),
                     how="outer", indicator=True, validate="one_to_one")
    if not z._merge.eq("both").all():
        raise ValueError("Las dos ejecuciones no deciden sobre las mismas casillas.")
    z = z.drop(columns="_merge")
    for col in cols:
        a, b = z[col], z[col+"_control"]
        z["cambio_"+col] = (~np.isclose(a, b, rtol=1e-10, atol=1e-11, equal_nan=True)
                            if col in NUMEROS else a.fillna("").ne(b.fillna("")))
    z["cambio"] = z[["cambio_"+c for c in cols]].any(axis=1)
    z["explicacion"] = np.where(z.cambio, z.alternativas_rechazadas.fillna("").str.cat(z.motivo, sep=";"),
                                 "misma_decision_metodo_valor_e_intervalo")
    guardar(z, "cambios_frente_control.csv")
    return z


def piloto(t):
    """Primer evento individual de cada piloto con respuesta; si todos se abstienen, mostrarlo."""
    from .diseno import entradas
    m, _, meta = entradas()
    trazas = pd.read_csv(PRIV/"trazabilidad.csv.gz", float_precision="round_trip")
    trazas = trazas.set_index(["sample_key", "variable"], verify_integrity=True)
    con = sqlite3.connect((RAIZ/"data/concentraciones_mM.db").resolve().as_uri()+"?mode=ro", uri=True)
    resultados = []
    try:
        for y in ("pep", "succ"):
            q = t[t.objetivo.eq(y) & t.clave.eq(FINAL) & t.prueba.eq("perturbacion")]
            fila = q.sort_values(["pred", "fold", "cultivo"], key=lambda x: x.isna() if x.name == "pred" else x,
                                 kind="stable").iloc[0]
            tr = trazas.loc[(fila.cultivo, y)]
            row = con.execute("SELECT sample_key, analyte_id, source_sheet, source_cell, value_mM, "
                              "unit_final, is_imputed FROM metabolite_measurements_mM WHERE measurement_uid=?",
                              (tr.measurement_uid,)).fetchone()
            if (row is None or row[:4] != (fila.cultivo, tr.analyte_id, tr.source_sheet, tr.source_cell)
                    or row[5:] != ("mM", 0) or fila.ocultas != y
                    or not np.allclose([row[4], tr.valor_mM, m.at[fila.cultivo, y]], fila.verdad,
                                       atol=1e-12, rtol=1e-11)):
                raise ValueError(f"La medición piloto no puede seguirse hasta la fuente: {y}.")
            plan = pd.read_csv(SALIDA/"particiones"/fila.fold/"atributos.csv.gz", keep_default_na=False)
            usados = ""
            if "/" in str(fila.metodo_elegido) and fila.metodo_elegido.split("/")[0].startswith("M"):
                cfg, metodo = fila.metodo_elegido.split("/")
                a = plan[(plan.objetivo == y) & (plan.config == cfg)].iloc[0]
                usados = a.atributos_bayes if metodo == "Bayes" else "|".join(filter(None, [a.metabolitos, a.proteinas]))
            resultados.append(dict(objetivo=y, cultivo=fila.cultivo, grupo_excluido=meta.at[fila.cultivo, "grupo"],
                                   fold=fila.fold, evento=fila.evento, ocultas=fila.ocultas,
                                   archivo="ishii.xlsx", hoja=row[2], celda_original=row[3], protocolo=tr.protocol,
                                   measurement_uid=tr.measurement_uid, analyte_id=tr.analyte_id,
                                   SQL_mM=row[4], matriz_mM=m.at[fila.cultivo, y], medicion_oculta_mM=fila.verdad,
                                   estimacion_mM=fila.pred, error_mM=fila.pred-fila.verdad, intervalo_inf=fila.lo90,
                                   intervalo_sup=fila.hi90, metodo=fila.metodo_elegido, decision=fila.estado,
                                   motivo=fila.motivo, perfil=fila.perfil, atributos=usados))
    finally:
        con.close()
    guardar(pd.DataFrame(resultados), "trazabilidad_piloto.csv")
