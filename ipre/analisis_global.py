"""Evaluación global Ishii: reutiliza el protocolo individual sin modificarlo."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .completar import completar, disponibilidad, soporte_cultivo
from .estudio import MEDIANA, POR_ID, ajustar_particion, particiones, validar
from .matriz import Base, RAIZ, identidad
from .seleccion import seleccionar_tres, tras_reajuste

POLITICA = "tolerancia_5"
ESTADOS = ["positiva", "cero_medido", "no_deteccion", "fuera_diseno", "otra_ausencia", "otro_valor"]
RESPUESTAS = ["estimacion_especifica", "sustitucion_general", "abstencion"]
TRAMOS = ["1-5", "6-14", "15-29"]


def caracterizar(base):
    """Una celda por serie Ishii y cultivo principal; conserva el código original."""
    ids = sorted(base.traza.loc[base.traza.fuente.eq("ISHII2007") &
                               base.traza.tipo.eq("intracellular"), "serie_modelo"].unique())
    filas, celdas = [], []
    for y in ids:
        t = disponibilidad(base, y).loc[base.principal].copy()
        v, c = t.observado_mM, t.codigo_original
        t["clase"] = np.select(
            [v.gt(0), v.eq(0), v.notna(), c.eq("not_detected_unspecified"),
             c.isin(["fuera_del_diseno", "fuera_diseno_fuente", "sin_corrida_de_serie",
                     "not_measured", "not_measured_by_design", "not_applicable"])],
            ["positiva", "cero_medido", "otro_valor", "no_deteccion", "fuera_diseno"],
            default="otra_ausencia")
        ident = identidad(base, y)
        n = int(v.gt(0).sum())
        candidatos = t.candidata & v.isna()
        t["elegible"] = candidatos & (ident != "requiere_revision")
        motivo = ("sin_positivos" if n == 0 else
                  "sin_no_detecciones_candidatas" if not candidatos.any() else
                  "identidad_pendiente" if ident == "requiere_revision" else "elegible")
        rec = t.clase.value_counts().reindex(ESTADOS, fill_value=0).to_dict()
        filas.append(dict(serie=y, nombre=base.series.at[y, "etiqueta"], identidad=ident,
                          motivo=motivo, **rec, candidatas_pre_identidad=int(candidatos.sum()),
                          faltantes_elegibles=int(t.elegible.sum())))
        celdas.append(t[["grupo", "codigo_original", "clase", "elegible"]]
                      .assign(serie=y).rename_axis("muestra").reset_index())
    s = pd.DataFrame(filas)
    c = pd.concat(celdas, ignore_index=True)
    s["tramo"] = pd.cut(s.positiva, [0, 5, 14, 29], labels=TRAMOS)
    assert s[ESTADOS].sum(axis=1).eq(len(base.principal)).all()
    assert s.faltantes_elegibles.sum() == c.elegible.sum()
    return s, c


def cobertura(series, aplicaciones):
    """Denominador: todos los faltantes elegibles, incluso sin regla."""
    s = series.loc[series.motivo.eq("elegible")].copy()
    a = aplicaciones.groupby(["serie", "estado"]).size().unstack(fill_value=0)
    a = a.reindex(index=s.serie, columns=RESPUESTAS, fill_value=0)
    s = s.join(a, on="serie")
    assert s[RESPUESTAS].sum(axis=1).equals(s.faltantes_elegibles)
    s["completados"] = s.estimacion_especifica + s.sustitucion_general
    s["cobertura_total"] = s.completados/s.faltantes_elegibles
    s["cobertura_especifica"] = s.estimacion_especifica/s.faltantes_elegibles
    g = s.groupby("tramo", observed=False).agg(
        series=("serie", "size"), faltantes_elegibles=("faltantes_elegibles", "sum"), completados=("completados", "sum"),
        **{k:(k,"sum") for k in RESPUESTAS}).reset_index()
    for k in RESPUESTAS:
        g[k+"_fraccion"] = g[k]/g.faltantes_elegibles.replace(0, np.nan)
    g["cobertura_total"] = g.completados/g.faltantes_elegibles.replace(0, np.nan)
    return s, g


def pareadas(externas, alternativas):
    """Empareja regla y mediana A en el mismo bloque, cultivo y verdad."""
    a = externas.loc[externas.protocolo.eq(POLITICA)].reset_index()
    b = alternativas.loc[alternativas.id.eq(MEDIANA.id)].reset_index()
    claves = ["muestra", "bloque", "grupo", "verdad_mM"]
    t = a[claves+["pred_mM", "configuracion"]].rename(columns={"pred_mM":"regla_mM"})
    t = t.merge(b[claves+["pred_mM"]].rename(columns={"pred_mM":"mediana_mM"}),
                on=claves, how="left", validate="one_to_one", indicator=True)
    if len(t) != len(b) or t.pop("_merge").ne("both").any():
        raise ValueError("La regla y la mediana no comparten el mismo inventario de mediciones ocultas")
    t["comun"] = np.isfinite(t.regla_mM) & np.isfinite(t.mediana_mM)
    t["error_regla_mM"] = (t.regla_mM-t.verdad_mM).abs()
    t["error_mediana_mM"] = (t.mediana_mM-t.verdad_mM).abs()
    return t


def resumen_error(t):
    p = t.loc[t.comun]
    a, b = p.error_regla_mM.mean(), p.error_mediana_mM.mean()
    delta = a-b
    return dict(positivos_ocultos=len(t), respondidos_regla=int(np.isfinite(t.regla_mM).sum()),
                respondidos_mediana=int(np.isfinite(t.mediana_mM).sum()), comunes=len(p),
                MAE_regla_mM=a, MAE_mediana_mM=b, delta_MAE_mM=delta,
                mejora_pct=100*(b-a)/b if b > 0 else np.nan,
                resultado=("sin_comparacion" if p.empty else "empate" if np.isclose(a,b,rtol=1e-9,atol=1e-12)
                           else "mejora" if a<b else "deterioro"))


def sensibilidad(t):
    """MAE micro sobre celdas comunes y macro de MAE por serie; sin reentrenar."""
    t = t.reset_index(drop=True)
    tri = t.loc[t.trietanolamina & t.comun]
    extremo = tri.error_regla_mM.nlargest(1).index
    filas = []
    for nombre, g in [("todas", t), ("sin_prediccion_extrema_trietanolamina", t.drop(extremo)),
                      ("sin_trietanolamina", t.loc[~t.trietanolamina])]:
        resumen = resumen_error(g)
        por = pd.DataFrame([resumen_error(v) for _,v in g.groupby("serie")])
        validas = por.loc[por.comunes.gt(0)] if not por.empty else por
        resumen.update(escenario=nombre, series=len(por), series_comparables=len(validas),
                       pares_excluidos=int(t.comun.sum())-resumen["comunes"],
                       MAE_macro_regla_mM=validas.MAE_regla_mM.mean() if len(validas) else np.nan,
                       MAE_macro_mediana_mM=validas.MAE_mediana_mM.mean() if len(validas) else np.nan)
        filas.append(resumen)
    return pd.DataFrame(filas)


def mapa_faltantes(s, c, destino):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    orden = s.sort_values(["positiva", "serie"]).serie
    cultivos = c[["muestra", "grupo"]].drop_duplicates().sort_values(["grupo", "muestra"])
    conteo = c.groupby("muestra").elegible.sum().reindex(cultivos.muestra)
    estilos = {
        "positiva": ("Medición positiva", "#296483"),
        "cero_medido": ("Cero medido", "#77c7bf"),
        "no_deteccion_elegible": ("No detección elegible", "#d98b47"),
        "no_deteccion": ("No detección fuera del conjunto elegible", "#e1e4e7"),
        "fuera_diseno": ("Fuera del diseño", "#999fa5"),
        "otra_ausencia": ("Otra ausencia", "#b486be"),
        "otro_valor": ("Otro valor", "#a34e57"),
    }
    clases = c.clase.mask(c.elegible, "no_deteccion_elegible")
    observadas = set(clases)
    presentes = [e for e in estilos if e in observadas]
    codigos = clases.map({e: i for i, e in enumerate(presentes)})
    mapa = c.assign(codigo=codigos).pivot(index="serie", columns="muestra", values="codigo")
    mapa = mapa.reindex(index=orden, columns=cultivos.muestra)

    fig, (ax, barras) = plt.subplots(2, figsize=(13, 8), sharex=True,
                                    height_ratios=[3, 1], layout="constrained")
    ax.imshow(mapa, aspect="auto", interpolation="nearest",
              cmap=ListedColormap([estilos[e][1] for e in presentes]), vmin=-.5, vmax=len(presentes)-.5)
    fig.suptitle(f"Disponibilidad experimental de las {len(orden)} series de Ishii", fontsize=15)
    ax.set(ylabel="Series ordenadas por número de positivos")
    ax.legend(handles=[Patch(color=estilos[e][1], label=estilos[e][0]) for e in presentes],
              loc="lower center", bbox_to_anchor=(.5, 1), ncol=min(4, len(presentes)),
              frameon=False, fontsize=9)
    barras.bar(range(len(cultivos)), conteo.to_numpy(), color="#376a66")
    barras.set(ylabel="Faltantes elegibles", xlabel="Cultivo y perturbación",
               title="Faltantes que cumplen los criterios de imputación en cada cultivo")
    barras.set_xticks(range(len(cultivos)),
                      [f"{m} · {g}" for m, g in cultivos.itertuples(index=False, name=None)],
                      rotation=60, ha="right", fontsize=8)
    fig.savefig(destino/"mapa_faltantes.png", dpi=160)
    plt.close(fig)


def figuras_resultados(g, calidad, destino):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    ax = g.set_index("tramo")[[k+"_fraccion" for k in RESPUESTAS]].plot.bar(
        stacked=True, figsize=(8, 4), color=["#296483", "#e3ac50", "#d8dcde"], rot=0)
    ax.set(ylabel="Porcentaje de faltantes elegibles", xlabel="Cultivos con una medición positiva", ylim=(0, 1))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.legend(["Predictores del cultivo", "Mediana", "Sin estimación"],
              loc="upper center", bbox_to_anchor=(.5, 1.17), ncol=3, fontsize=9)
    ax.figure.tight_layout()
    ax.figure.savefig(destino/"cobertura_tramos.png",dpi=160)
    plt.close(ax.figure)
    q = calidad.loc[calidad.comunes.gt(0)].sort_values("delta_MAE_mM")
    if len(q):
        fig, axs = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
        tri = q.trietanolamina
        for ax, tabla, titulo in zip(axs, [q, q.loc[~tri]], ["Todas las series comparables", "Sin trietanolamina"]):
            ax.scatter(range(len(tabla)), tabla.delta_MAE_mM, s=13, color="#296483")
            ax.axhline(0, color="#555555", lw=1)
            ax.set(title=titulo, xlabel="Series ordenadas por diferencia de MAE", ylabel="MAE regla − mediana (mM)")
        fig.savefig(destino/"delta_MAE_series.png",dpi=160)
        plt.close(fig)


def evaluar_serie(base, y):
    """Valida y completa una serie con el mismo protocolo que el estudio individual."""
    with threadpool_limits(limits=1):
        externas, alternativas, *_ = validar(base, y)
        p = pareadas(externas, alternativas)
        nombre = base.series.at[y, "etiqueta"]
        p["serie"] = y
        p["nombre"] = nombre
        etiqueta = f"{nombre} {y}".casefold()
        p["trietanolamina"] = "triethanolamine" in etiqueta or "trietanolamina" in etiqueta
        if p.trietanolamina.any():
            bloques = list(particiones(base.principal, base.meta.grupo, 5))
            elegidas = externas.loc[externas.protocolo.eq(POLITICA)]
            detalles = []
            for fila in p.itertuples():
                if pd.isna(fila.configuracion) or not POR_ID[fila.configuracion].p:
                    detalles.append(None)
                    continue
                atributos = json.loads(elegidas.at[fila.muestra, "atributos"])
                donantes, _ = bloques[fila.bloque]
                soporte = soporte_cultivo(base, y, fila.muestra, POR_ID[fila.configuracion],
                                          atributos, entrenamiento_ishii=donantes)
                por_predictor = soporte["por_predictor"]
                for predictor, detalle in por_predictor.items():
                    detalle["etiqueta"] = base.series.at[predictor, "etiqueta"]
                    detalle["unidad"] = base.series.at[predictor, "unidad_comparable"]
                detalles.append(json.dumps(por_predictor, ensure_ascii=False))
            p["soporte_predictores"] = detalles
        planes, reglas, interna = seleccionar_tres(base, y, base.principal)
        consulta = base.principal[base.fisica.loc[base.principal, y].isna()]
        ajuste = ajustar_particion(base, y, base.principal, consulta, aplicacion=True)
        planes = tras_reajuste(planes, ajuste, interna, reglas)
        f = completar(base, y, planes[POLITICA], ajuste, disponibilidad(base, y))
        a = f.loc[f.candidata & f.cohorte.eq("Ishii_principal"),
                  ["grupo", "estado", "metodo", "configuracion", "prioridad", "motivo"]].reset_index()
    return a.assign(serie=y), p


def ejecutar(base=None, destino=RAIZ/"resultados"/"global_ishii", *, solo_caracterizar=False, procesos=1):
    if procesos < 1:
        raise ValueError("Se requiere al menos un proceso")
    base = Base() if base is None else base
    destino = Path(destino)
    destino.mkdir(parents=True,exist_ok=True)
    s,c = caracterizar(base)
    s.to_csv(destino/"caracterizacion_series.csv",index=False)
    c.to_csv(destino/"mapa_faltantes.csv",index=False)
    s.groupby("motivo").agg(
        series=("serie", "size"), **{estado: (estado, "sum") for estado in ESTADOS},
        candidatas_pre_identidad=("candidatas_pre_identidad", "sum"),
        faltantes_elegibles=("faltantes_elegibles", "sum")
    ).to_csv(destino/"reconciliacion.csv")
    for nombre, claves in [("perturbacion", ["grupo", "clase", "codigo_original"]),
                           ("cultivo", ["muestra", "grupo", "clase"])]:
        c.groupby(claves, dropna=False).agg(
            celdas=("serie", "size"), faltantes_elegibles=("elegible", "sum")
        ).to_csv(destino/f"faltantes_por_{nombre}.csv")
    esperado = pd.DataFrame({"indicador":["series_Ishii","series_elegibles","faltantes_elegibles"],
                             "referencia":[579,184,3128],
                             "calculado":[len(s),int(s.motivo.eq("elegible").sum()),int(s.faltantes_elegibles.sum())]})
    esperado["diferencia"] = esperado.calculado-esperado.referencia
    esperado.to_csv(destino/"control_recuentos.csv",index=False)
    print(esperado.to_string(index=False),flush=True)
    mapa_faltantes(s, c, destino)
    if solo_caracterizar:
        return destino
    aplicaciones, predicciones = [], []
    elegibles = s.loc[s.motivo.eq("elegible")]
    evaluar = partial(evaluar_serie, base)
    with ExitStack() as recursos:
        if procesos == 1:
            resultados = map(evaluar, elegibles.serie)
        else:
            pool = recursos.enter_context(ProcessPoolExecutor(max_workers=procesos))
            resultados = pool.map(evaluar, elegibles.serie, chunksize=3)
        for i, (a, p) in enumerate(resultados, 1):
            print(f"{i}/{len(elegibles)} {p.serie.iloc[0]}", flush=True)
            aplicaciones.append(a)
            predicciones.append(p)
    a = pd.concat(aplicaciones,ignore_index=True)
    p = pd.concat(predicciones,ignore_index=True)
    claves = ["serie", "muestra", "grupo"]
    for tabla, esperado, etapa in [(a, c.loc[c.elegible], "aplicación"),
                                   (p, c.loc[c.clase.eq("positiva") & c.serie.isin(elegibles.serie)], "validación")]:
        actuales = tabla.set_index(claves, verify_integrity=True).index
        objetivo = esperado.set_index(claves, verify_integrity=True).index
        if not actuales.symmetric_difference(objetivo).empty:
            raise ValueError(f"Las celdas de {etapa} difieren del inventario experimental")
    cobertura_s,g = cobertura(s,a)
    calidad = pd.DataFrame([dict(serie=y, trietanolamina=v.trietanolamina.iloc[0], **resumen_error(v))
                            for y, v in p.groupby("serie")])
    calidad = cobertura_s[["serie", "nombre", "positiva", "tramo", "faltantes_elegibles", "completados"]].merge(
        calidad, on="serie", how="left", validate="one_to_one")
    assert calidad.comunes.notna().all()
    tri = p.loc[p.trietanolamina]
    tri_bloques = pd.DataFrame([dict(serie=y,bloque=b,**resumen_error(v))
                                for (y,b),v in tri.groupby(["serie","bloque"])],
                               columns=["serie","bloque",*resumen_error(p.iloc[:0]).keys()])
    for nombre,tabla in [("cobertura_series",cobertura_s),("cobertura_tramos",g),
                         ("aplicaciones",a),("metodos_por_serie",a.groupby(["serie","estado","metodo"],dropna=False).size().rename("celdas").reset_index()),
                         ("predicciones_pareadas",p),("calidad_series",calidad),
                         ("trietanolamina_bloques",tri_bloques),("trietanolamina_predicciones",tri),
                         ("sensibilidad_global",sensibilidad(p))]:
        tabla.to_csv(destino/(nombre+".csv"),index=False)
    figuras_resultados(g, calidad, destino)
    return destino


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--salida",type=Path,default=RAIZ/"resultados"/"global_ishii")
    parser.add_argument("--solo-caracterizar",action="store_true")
    parser.add_argument("--procesos", type=int, default=1, help="Número de series que se evalúan en paralelo")
    args = parser.parse_args()
    print(ejecutar(destino=args.salida, solo_caracterizar=args.solo_caracterizar, procesos=args.procesos))
