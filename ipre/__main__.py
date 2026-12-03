"""Uso: python -m ipre "nombre o identificador de la serie intracelular"."""
import argparse
import hashlib
import json
import platform
import sys
from importlib.metadata import version
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .asociaciones import vector
from .comparabilidad import mannwhitney_predictores
from .comparar_final import cambios_correlacion, cambios_estadisticos, describir, estadisticas
from .completar import completar, disponibilidad
from .estudio import FAMILIAS, OPCIONES, POR_ID, ajustar_particion, validar
from .figuras_diagnostico import figura_comparabilidad, figura_error, figura_individual, figura_soporte
from .informe_estudio import (aporte_texto, comparar, comparar_protocolos, escribir_json,
                             estabilidad_coeficientes, evidencia_incremental, figura_original, figuras, informe)
from .matriz import AUX, BD, RAIZ, Base, buscar, identidad, resolver
from .seleccion import TOLERANCIA_MAE, contrastar_jerarquia, seleccionar_tres, tras_reajuste

RESULTADOS = RAIZ / "resultados"
ENTRADAS = [BD, AUX, RAIZ/"sources/ishii.xlsx", RAIZ/"auditoria/homologacion_maestra.csv",
            RAIZ/"auditoria/metadatos.csv"]


def carpeta_objetivo(objetivo):
    return quote(objetivo.replace(":", "__"), safe="").replace("%", "~")


def preparar(base, destino):
    """Exportación opcional de la infraestructura, sin ajustar ningún modelo."""
    destino.mkdir(parents=True, exist_ok=True)
    t = base.traza
    original = t.pivot(index="muestra", columns="variable", values="valor")
    mascara = t.pivot(index="muestra", columns="serie_modelo", values="estado").reindex(base.meta.index)
    for fuente, ids in base.meta.groupby("dataset_id").groups.items():
        ajenas = mascara.columns.difference(t.loc[t.fuente.eq(fuente), "serie_modelo"])
        mascara.loc[ids, ajenas] = "fuera_diseno_fuente"
    for _, g in t[t.tipo.isin(["ARNm", "proteina"])].groupby(["tipo", "serie"]):
        ids = base.meta.index[base.meta.dataset_id.eq("ISHII2007") & ~base.meta.index.isin(g.muestra)]
        mascara.loc[ids, g.serie_modelo.unique()] = "sin_corrida_de_serie"
    mascara = mascara.fillna("sin_registro_muestra_serie")
    for c in base.fisica.columns.difference(mascara.columns):
        mascara[c] = np.where(base.fisica[c].notna(), "reported", "sin_registro_muestra_serie")
    dic = t[["serie_modelo", "variable", "etiqueta", "tipo", "fuente", "unidad", "divisor",
             "hoja", "protocolo"]].drop_duplicates().reset_index(drop=True).copy()
    dic["unidad_comparable"] = dic.unidad.where(~dic.tipo.isin(["intracellular","extracellular"]), "mM")
    for c, unidad in [("dry_cell_weight_g_per_L", "g/L"), ("dilution_rate_h_inv", "h^-1")]:
        dic.loc[len(dic)] = [c, c, c, "experimental", "ISHII2007", unidad, 1., "metadatos", None, unidad]
    dic.to_csv(destino/"diccionario.csv", index=False)
    for nombre, tabla in [("matriz_original", original), ("matriz_comparable", base.fisica),
                          ("mascara", mascara), ("matriz_transformada", base.x)]:
        tabla.to_csv(destino/(nombre+".csv.gz"), compression={"method":"gzip", "mtime":0})
    t.to_csv(destino/"trazabilidad.csv.gz", index=False, compression={"method":"gzip", "mtime":0})
    base.meta.to_csv(destino/"muestras.csv")
    base.pares.to_csv(destino/"homologacion.csv", index=False)
    return destino


def estudiar(objetivo, *, base=None, salida=RESULTADOS):
    """Ejecuta desde los originales. El directorio y la matriz son específicos del objetivo."""
    base = Base() if base is None else base
    y = resolver(base, objetivo)
    d = Path(salida)/"objetivos"/carpeta_objetivo(y)
    d.mkdir(parents=True, exist_ok=True)
    muestras = disponibilidad(base, y)
    muestras.to_csv(d/"disponibilidad.csv")
    caracter = []
    for cohorte, g in muestras.groupby("cohorte", sort=False):
        positivas = g.observado_mM.gt(0)
        caracter.append(dict(cohorte=cohorte, muestras=len(g), **describir(g.observado_mM),
                             positivas=positivas.sum(), grupos_positivos=g.loc[positivas, "grupo"].nunique(),
                             candidatas=g.candidata.sum(), codigos=json.dumps(g.codigo_original.value_counts().to_dict())))
    pd.DataFrame(caracter).to_csv(d/"caracterizacion.csv", index=False)
    ids = base.principal
    faltan = muestras.index[muestras.candidata]
    disp = base.x.loc[faltan if len(faltan) else ids].notna().mean()
    rank = vector(base.x, y, base.meta.index[base.meta.dataset_id.eq("ISHII2007")],
                  base.gerosa, disp).join(base.series)
    pares_principales = base.x.loc[ids].notna().mul(base.x.loc[ids, y].notna(), axis=0).sum()
    rank["n_ishii_principal"] = pares_principales
    rank["n_ishii_WT_otra_dilucion"] = rank.n_ishii - rank.n_ishii_principal
    rank["n_huecos_con_atributo"] = base.x.loc[faltan].notna().sum()
    rank["n_huecos"] = len(faltan)
    rank["disponibilidad_en_huecos"] = rank.n_huecos_con_atributo / (len(faltan) or np.nan)
    rank["admisible_exploratorio"] = (rank.n_ishii_principal >= 4) & rank.rho.notna() & (rank.disponibilidad > 0) & (
        ~rank.index.isin(base.incompatibles(y)))
    rank = rank.sort_values("puntaje", ascending=False, kind="stable")

    por_familia = rank.assign(cuatro_pares=rank.n_ishii_principal.ge(4)).groupby("familia").agg(
        series=("tipo","size"), con_cuatro_pares_Ishii=("cuatro_pares","sum"),
        max_pares_Ishii=("n_ishii_principal","max"), con_asociacion_y_disponibilidad=(
            "admisible_exploratorio","sum"))
    por_familia.to_csv(d/"disponibilidad_atributos.csv")
    figura_original(d/"figuras", y, muestras, rank)
    with threadpool_limits(limits=1):
        externas, largo, decisiones, fichas, folds = validar(base, y)
        # Se vuelve a seleccionar con particiones internas de los 30 cultivos.
        # Ninguno de los cinco resultados de prueba se pasa a esta función.
        planes, reglas, interna = seleccionar_tres(base, y, ids)
        consulta = ids[base.fisica.loc[ids, y].isna()]
        ajuste = ajustar_particion(base, y, ids, consulta, aplicacion=True)
    reglas["reajuste"] = reglas.id.map(lambda c: ajuste.fichas.get(c, {}).get(
        "motivo", "ajustado" if c in ajuste.fichas else "fuente_u_objetivo_sin_soporte"))
    planes = tras_reajuste(planes, ajuste, interna, reglas)
    plan = planes["tolerancia_5"]
    ref = next(iter(reglas.referencia.dropna()), None)
    banda_final = contrastar_jerarquia(plan, interna, ref)
    finales = {nombre: completar(base, y, p, ajuste, muestras) for nombre, p in planes.items()}
    final = finales["tolerancia_5"]
    principal = final.loc[ids]
    valid = externas[externas.protocolo.eq("tolerancia_5")].copy()
    externas.to_csv(d/"validacion_protocolos.csv")
    resumenes, contrastes = comparar_protocolos(y, externas, finales, planes)
    resumenes.to_csv(d/"comparacion_protocolos.csv", index=False)
    contrastes.to_csv(d/"efecto_tolerancia.csv", index=False)
    pd.concat({k:g.loc[ids, ["estado","configuracion","pred_mM","final_mM","motivo","prioridad",
                              "metodo","atributos","fuente_entrenamiento","n_entrenamiento","sigma_z","sigma_log",
                              "inferior_mM","superior_mM","donantes_con_solapamiento","n_fuera_rango",
                              "n_fuera_q10_q90"]] for k,g in finales.items()},
              names=["protocolo","muestra"]).to_csv(d/"aplicacion_protocolos.csv")
    reglas["predictores_reajuste"] = reglas.id.map(lambda c: json.dumps(ajuste.fichas.get(c, {}).get("atributos", [])))
    elegidos = {p for r in plan for p in ajuste.fichas[r["id"]]["atributos"]}
    rank["motivo_exploratorio"] = np.select(
        [rank.index.isin(base.incompatibles(y)), rank.n_ishii_principal.lt(4), rank.rho.isna(),
         rank.disponibilidad.le(0), rank.index.isin(elegidos)],
        ["identidad coincidente", "menos de cuatro pares principales", "correlación indefinida",
         "no disponible en los cultivos pertinentes", "incluido en la jerarquía reajustada"],
        default="candidato exploratorio; no elegido en el reajuste")
    rank.to_csv(d/"spearman.csv")
    mw = mannwhitney_predictores(base, y, muestras)
    mw["en_jerarquia"] = mw.predictor.isin(elegidos)
    mw.to_csv(d/"mannwhitney.csv", index=False)
    valid.to_csv(d/"validacion.csv")
    largo.to_csv(d/"predicciones_configuraciones.csv.gz", compression={"method":"gzip", "mtime":0})
    reglas.to_csv(d/"seleccion_interna_final.csv", index=False)
    restricciones = [{"criterio":c.removeprefix("pasa_"), "evaluables":reglas[c].notna().sum(),
                      "no_cumplen":reglas[c].eq(False).sum()} for c in reglas if c.startswith("pasa_")]
    pd.DataFrame(restricciones).to_csv(d/"restricciones.csv", index=False)
    decisiones.to_csv(d/"seleccion_por_bloque.csv", index=False)
    folds.to_csv(d/"particiones.csv", index=False)
    fichas_finales = pd.DataFrame([dict(id=c, bloque="reajuste", **f) for c,f in ajuste.fichas.items()])
    diag = pd.concat([fichas, fichas_finales], ignore_index=True)
    for c in ["atributos", "coef", "rho", "pares_ishii", "residuos_train_z"]:
        if c in diag:
            diag[c] = diag[c].map(lambda v: json.dumps(v) if isinstance(v, list) else "")
    diag.to_csv(d/"ajustes_y_predictores.csv.gz", index=False, compression={"method":"gzip", "mtime":0})
    estabilidad_coeficientes(fichas).to_csv(d/"estabilidad_coeficientes.csv", index=False)
    modelos, fuentes, paneles = comparar(valid, largo, fichas, d)
    resumen = modelos.iloc[0].to_dict()
    aviso = ""
    if resumen["n"] == 0:
        aviso = "La jerarquía no emitió predicciones externas evaluables."
    elif resumen["cobertura_intervalo"] < .90:
        aviso = "La cobertura externa de los intervalos quedó por debajo del 90 % nominal."
    final["advertencia_validacion"] = aviso
    final.to_csv(d/"serie_final.csv")
    final[final.pred_mM.notna()].to_csv(d/"imputaciones.csv")
    final[final.estado.eq("abstencion")].to_csv(d/"abstenciones.csv")
    stats = estadisticas(principal)
    stats.to_csv(d/"estadisticas_pre_post.csv", index=False)
    predictores = list(dict.fromkeys([c for r in plan for c in ajuste.fichas.get(r["id"], {}).get("atributos", [])]
                                    + list(rank[rank.admisible_exploratorio].groupby("familia", sort=False).head(2).index)))
    cambios = pd.concat([cambios_estadisticos(g.loc[ids]).assign(protocolo=k)
                         for k,g in finales.items()], ignore_index=True)
    cambios.to_csv(d/"cambios_pre_post.csv", index=False)
    asociaciones = pd.concat([cambios_correlacion(g.loc[ids],base.x,predictores).assign(protocolo=k)
                              for k,g in finales.items()], ignore_index=True)
    asociaciones.to_csv(d/"correlaciones_pre_post.csv", index=False)
    ev = evidencia_incremental(fuentes, paneles, plan)
    ev.to_csv(d/"evidencia_incremental.csv", index=False)
    aporte = {r["informacion"]:aporte_texto(r) for r in ev.to_dict("records")}
    faltas = principal.observado_mM.isna()
    candidatos_bayes = modelos[modelos.metodo.eq("iterativo") & modelos.n_con_sigma.gt(0)]
    ejemplo = None
    if not candidatos_bayes.empty:
        ejemplo = candidatos_bayes.sort_values(["n_con_sigma","grupos","p","id"],
                                                ascending=[False,False,True,True]).iloc[0].to_dict()
    figdir = d/"figuras"
    diagnosticos_figuras = {
        "comparabilidad_predictores": figura_comparabilidad(figdir, base, y, muestras, mw, rank),
        "incertidumbre_individual": figura_individual(figdir, principal),
        "incertidumbre_y_error": figura_error(figdir, valid, largo, ejemplo),
        "soporte_experimental": figura_soporte(figdir, base, principal),
    }
    # Al repetir en la misma carpeta, retirar solo los paneles condicionales ya sin datos.
    mensajes = {}
    for nombre, (generada, mensaje) in diagnosticos_figuras.items():
        mensajes[nombre] = mensaje
        if not generada:
            (figdir/(nombre+".png")).unlink(missing_ok=True)
    diagnostico_mw = {}
    for nombre, g in mw.groupby("contraste"):
        ev_mw = g[g.estado.eq("evaluable")]
        elegidas = g[g.en_jerarquia]
        diagnostico_mw[nombre] = dict(predictores=len(g), evaluables=len(ev_mw),
                                      q_menor_005=int(ev_mw.q_BH.lt(.05).sum()),
                                      elegidos_evaluables=int(elegidas.p.notna().sum()),
                                      elegidos_q_menor_005=int(elegidas.q_BH.lt(.05).sum()))
    info = dict(objetivo=y, nombre=base.series.at[y, "etiqueta"], identidad=identidad(base, y),
                unidad="mM", tolerancia_MAE=TOLERANCIA_MAE,
                referencia_interna=ref, jerarquia_vs_referencia_interna=banda_final,
                comparacion_protocolos=resumenes.to_dict("records"), efectos=contrastes.to_dict("records"),
                advertencia_validacion=aviso, fuentes={"A":"Ishii principal", "B":"Ishii principal + Gerosa MMC2"},
                metodo_de_intervalo="BayesianRidge.predict(return_std=True), intervalo predictivo central del 90 %",
                jerarquia=[dict(**r, ajuste=ajuste.fichas.get(r["id"], {"motivo":"sin_ajuste_final"}))
                           for r in plan], aportes=aporte, evaluacion_externa=resumen,
                aplicacion=dict(observadas=int((~faltas).sum()), faltantes=int(faltas.sum()),
                                bayesianas=int(principal.metodo.eq("iterativo").sum()),
                                con_sigma=int(principal.sigma_z.notna().sum()),
                                candidatas=int(principal.candidata.sum()), especificas=int(principal.estado.eq(
                                    "estimacion_especifica").sum()), generales=int(principal.estado.eq(
                                    "sustitucion_general").sum()), pendientes=int(principal.final_mM.isna().sum())),
                incertidumbre_bayes_ejemplo=ejemplo, comparabilidad=diagnostico_mw,
                soporte=dict(especificas=principal.estado.eq("estimacion_especifica").sum(),
                             fuera_rango=principal.n_fuera_rango.gt(0).sum(),
                             fuera_q10_q90=principal.n_fuera_q10_q90.gt(0).sum()),
                figuras_diagnostico=mensajes,
                motivos_descarte=reglas.motivo.value_counts().to_dict(), semilla=42,
                python=platform.python_version(), versiones={p:version(p) for p in
                    ["numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "openpyxl"]},
                entradas_sha256={str(p.relative_to(RAIZ)):hashlib.sha256(p.read_bytes()).hexdigest() for p in ENTRADAS})
    escribir_json(d/"metodologia_seleccionada.json", info)
    figuras(d/"figuras", final, valid, modelos, reglas, plan, ev)
    informe(d, y, info["nombre"], principal, reglas, plan, ajuste, banda_final, resumenes, contrastes,
            ev, cambios[cambios.protocolo.eq("tolerancia_5")],
            asociaciones[asociaciones.protocolo.eq("tolerancia_5")], aviso, info)
    return d


def main():
    parser = argparse.ArgumentParser(description="Evaluar e imputar una sola serie intracelular.")
    parser.add_argument("objetivo", help="Nombre, ID de serie, o 'preparar' para exportar la matriz integrada.")
    parser.add_argument("--buscar", action="store_true", help="Mostrar las series coincidentes sin entrenar.")
    args = parser.parse_args()
    base = Base()
    if args.buscar:
        print(buscar(base, args.objetivo).to_string(index=False))
    elif args.objetivo == "preparar":
        print(preparar(base, RESULTADOS/"preparacion"))
    else:
        try:
            y = resolver(base, args.objetivo, preguntar=input if sys.stdin.isatty() else None)
        except ValueError as e:
            parser.exit(2, str(e)+"\n")
        print(estudiar(y, base=base))


if __name__ == "__main__":
    main()
