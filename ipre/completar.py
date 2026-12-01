"""Bloque 7: aplica el catálogo congelado a una copia, sin encadenar imputaciones."""
import hashlib
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .asociaciones import cargar
from .estudio import CARPETA, evaluar
from .matriz import RAIZ, datos

DESTINO = RAIZ / "resultados" / "final"


def identidad(fila):
    if fila.fila_elegida_ishii:
        return "homologada"
    nombre = fila.original_label
    if (fila.composite or "+" in nombre or fila.nombre_repetido_en_base
            or nombre.startswith(("Divalent ion", "?"))
            or nombre in {"Glycerophosphorate", "Keramine"}
            or fila.source_row in {52, 132, 133, 524}):
        return "requiere_revision"
    return "nominal_Ishii"


def reconstruir(x, tipo, nombres, meta, catalogo):
    ids = meta.index[meta.cohorte.eq("Ishii_principal")]
    fuentes = meta.index[meta.dataset_id.eq("MMC2")]
    clase = tipo.map(lambda v: "met" if v in ("intracellular", "extracellular") else
                     "prot" if v == "proteina" else "flujo" if v.startswith("flujo") else "otro")
    etiquetas = nombres.astype(str).str.lower().copy()
    h = pd.read_csv(RAIZ/"auditoria/homologacion_maestra.csv")
    for par in h[h.fila_elegida_ishii.eq(True)].itertuples():
        etiquetas["comun:"+par.metabolito] = par.original_label.lower()
    predicciones = {}
    for esc, reglas in catalogo.groupby("escenario"):
        ys = reglas.objetivo.unique()
        tr = ids if esc == "A" else ids.append(fuentes)
        pred, fichas = evaluar(x, clase, etiquetas.to_numpy(), tr, ids, ids,
                               x.columns.get_indexer(ys), diagnostico=True)
        cotejo = reglas.merge(fichas, on=["objetivo", "modelo"], validate="1:1",
                              how="left", suffixes=("_plan", "_fit"))
        if not cotejo.atributos_plan.eq(cotejo.atributos_fit).all():
            raise ValueError("Los atributos reajustados difieren del catálogo validado")
        predicciones[esc] = pred.set_index(["muestra", "objetivo"])
    return predicciones


def completar():
    x, tipo, nombres, meta, original = cargar()
    trazas, _, _ = datos()
    manifiesto = json.loads((RAIZ/"resultados/ejecucion.json").read_text())
    for ruta, firma in manifiesto["sha256"].items():
        if hashlib.sha256((RAIZ/ruta).read_bytes()).hexdigest() != firma:
            raise ValueError("Entrada modificada: "+ruta)
    cat = pd.read_csv(CARPETA/"catalogo_final.csv.gz").sort_values("orden")
    dec = pd.read_csv(CARPETA/"decision_por_objetivo.csv").set_index("objetivo")
    for y, reglas in cat.groupby("objetivo"):
        if not (reglas.escenario.eq(dec.at[y,"escenario_recomendado"]).all()
                and len(reglas) == dec.at[y,"opciones_ajustadas"]):
            raise ValueError("Catálogo y decisiones incompatibles")
    with threadpool_limits(limits=1):
        pred = reconstruir(x, tipo, nombres, meta, cat)
    planes = dict(tuple(cat.groupby("objetivo")))
    maestro = pd.read_csv(RAIZ/"auditoria/homologacion_maestra.csv")
    h = maestro[maestro.analyte_id.str.startswith("ISHII:metabolites:", na=False)]
    identidades = {r.analyte_id: identidad(r) for r in h.itertuples()}
    t = trazas[trazas.tipo.eq("intracellular")]
    soporte = set(zip(t.loc[t.valor.gt(0),"fuente"], t.loc[t.valor.gt(0),"serie_modelo"]))
    final = original.copy()
    registro = []
    for r in t[t.valor.isna()].itertuples():
        i, y = r.muestra, r.serie_modelo
        m = meta.loc[i]
        fila = dict(muestra=i, objetivo=y, etiqueta=r.etiqueta, fuente=r.fuente,
                    cohorte=m.cohorte, condicion=m.cultivo, carbono=m.carbono, grupo=m.grupo,
                    dilucion_h_inv=m.dilution_rate_h_inv, registro_fuente=r.registro,
                    hoja=r.hoja, celda=r.celda, ausencia=r.estado,
                    candidata=(r.estado=="not_detected_unspecified" and (r.fuente,y) in soporte),
                    identidad=identidades.get(r.variable,"identidad_fuente"), estado="abstencion")
        if m.cohorte != "Ishii_principal":
            motivo = "cohorte_no_validada_para_aplicacion"
        elif not fila["candidata"]:
            motivo = "ausencia_no_autorizada_o_sin_medicion_positiva"
        elif fila["identidad"] == "requiere_revision":
            motivo = "identidad_ambigua"
        elif y not in planes:
            motivo = "sin_regla_validada_y_reajustable"
        else:
            motivo = "ninguna_opcion_con_soporte_en_este_cultivo"
            rechazadas = []
            for plan in planes[y].itertuples():
                p = pred[plan.escenario].loc[(i,y)]
                valor = p.get(plan.modelo,np.nan)
                if not np.isfinite(valor):
                    rechazadas.append(plan.modelo)
                    continue
                attrs = json.loads(plan.atributos)
                medidos = {k:float(original.at[i,k]) for k in attrs if k in original and
                           np.isfinite(x.at[i,k])}
                fila.update(estado="sustitucion_general" if plan.modelo=="mediana" else "estimacion_con_soporte",
                            escenario=plan.escenario, modelo=plan.modelo, atributos=plan.atributos,
                            atributos_observados=json.dumps(medidos), pred_mM=valor,
                            pred_z=(np.log(valor)-p.media_log)/p.escala_log,
                            media_log=p.media_log, escala_log=p.escala_log, radio90_mM=plan.radio,
                            inferior_mM=max(0.,valor-plan.radio),superior_mM=valor+plan.radio,
                            orden=plan.orden, grupos_calibracion=plan.grupos)
                final.at[i,y] = valor
                motivo = "control_general_validado" if not attrs else "regla_validada_con_radio_admisible"
                break
            fila["opciones_sin_respuesta"] = ";".join(rechazadas)
        fila["motivo"] = motivo
        registro.append(fila)
    log = pd.DataFrame(registro)
    principales = original.loc[meta.cohorte.eq("Ishii_principal")]
    log["minimo_observado_Ishii_mM"] = log.objetivo.map(principales.min())
    log["maximo_observado_Ishii_mM"] = log.objetivo.map(principales.max())
    log["fuera_del_rango_Ishii"] = (~log.pred_mM.between(
        log.minimo_observado_Ishii_mM, log.maximo_observado_Ishii_mM)).where(log.pred_mM.notna())
    comprobar(original, final, log)
    return original, final, log, meta, tipo, nombres


def comprobar(original, final, log):
    pd.testing.assert_frame_equal(final.where(original.notna()), original)
    aceptadas = log[log.estado.ne("abstencion")].set_index(["muestra","objetivo"])
    nuevas = final.where(original.isna()).stack()
    assert nuevas.index.is_unique and aceptadas.index.is_unique and set(nuevas.index)==set(aceptadas.index)
    np.testing.assert_allclose(nuevas.sort_index(),aceptadas.pred_mM.sort_index())
    np.testing.assert_allclose(np.exp(aceptadas.pred_z*aceptadas.escala_log+aceptadas.media_log),aceptadas.pred_mM)
    assert (aceptadas.pred_mM.gt(0) & aceptadas.inferior_mM.le(aceptadas.pred_mM)
            & aceptadas.superior_mM.ge(aceptadas.pred_mM)).all()
    assert aceptadas.candidata.all() and aceptadas.cohorte.eq("Ishii_principal").all()


def ejecutar():
    from .comparar_final import analizar
    DESTINO.mkdir(parents=True,exist_ok=True)
    original, final, log, meta, tipo, nombres = completar()
    final.to_csv(DESTINO/"matriz_final.csv.gz")
    for nombre, tabla in [("imputaciones",log[log.estado.ne("abstencion")]),
                          ("abstenciones",log[log.estado.eq("abstencion")])]:
        tabla.to_csv(DESTINO/(nombre+".csv.gz"),index=False)
    # Preserva la distinción entre fuera de diseño, sin corrida y no detección.
    flags = pd.read_csv(RAIZ/"resultados/mascara.csv.gz", index_col=0).loc[original.index, original.columns].copy()
    if flags.isna().any().any():
        raise ValueError("La máscara de procedencia está incompleta")
    flags[original.notna()] = "observada"
    for r in log[log.estado.ne("abstencion")].itertuples():
        flags.at[r.muestra,r.objetivo] = r.estado
    flags.to_csv(DESTINO/"procedencia_final.csv.gz")
    resumen = analizar(DESTINO, original, final, log, meta, tipo, nombres)
    entradas = [CARPETA/"decision_por_objetivo.csv", CARPETA/"catalogo_final.csv.gz",
                CARPETA/"predicciones.csv.gz", RAIZ/"resultados/ejecucion.json",
                RAIZ/"resultados/mascara.csv.gz"]
    firmas = {str(p.relative_to(RAIZ)):hashlib.sha256(p.read_bytes()).hexdigest() for p in entradas}
    (DESTINO/"insumos.json").write_text(json.dumps(firmas, indent=2)+"\n")
    return resumen


if __name__=="__main__":
    print(ejecutar().to_string(index=False))
