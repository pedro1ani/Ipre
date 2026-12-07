"""Tablas y figuras globales a partir de CSV. Este módulo nunca ajusta modelos."""

import json
from pathlib import Path

from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from .analisis_global import ESTADOS as CLASES, RESPUESTAS, TRAMOS, resumen_error, sensibilidad
from .vistas import (
    ABSTENCION,
    COLORES,
    COLOR_METODO,
    DETERIORO,
    ESPECIFICA,
    ESTADOS,
    MEDIANA,
    MEDIDO,
    MEJORA,
    METODOS,
    grafico,
    numero,
    tabla,
    texto,
)

INVENTARIO = ("caracterizacion_series", "mapa_faltantes", "reconciliacion")
RESULTADOS = ("aplicaciones", "cobertura_series", "calidad_series", "predicciones_pareadas")
MOTIVOS = {
    "sin_positivos": "Sin positivos",
    "sin_no_detecciones_candidatas": "Sin faltantes candidatos",
    "identidad_pendiente": "Identidad pendiente",
    "elegible": "Serie elegible",
}
COMANDO = "python -m ipre.analisis_global --procesos 4"


def cargar(directorio):
    ruta = Path(directorio)
    datos = {}
    for nombre in (*INVENTARIO, *RESULTADOS):
        archivo = ruta / f"{nombre}.csv"
        if not archivo.exists():
            copias = [p for p in ruta.glob(f"{nombre}(*).csv") if p.stem[len(nombre) + 1 : -1].isdigit()]
            if len(copias) > 1:
                raise ValueError(
                    f"Hay varias copias de {nombre}. Conserve la ejecución elegida como {nombre}.csv en {ruta}."
                )
            if not copias:
                continue
            (archivo,) = copias
        datos[nombre] = pd.read_csv(archivo)

    for conjunto in (INVENTARIO, RESULTADOS):
        faltan = [f"{n}.csv" for n in conjunto if n not in datos]
        if faltan:
            texto(
                "Faltan "
                + ", ".join(f"`{x}`" for x in faltan)
                + f". Puede copiar los CSV existentes en esta carpeta. Para generarlos desde las fuentes ejecute `{COMANDO}` desde la raíz y vuelva a ejecutar el cuaderno. "
                "Para exportar solo el inventario añada `--solo-caracterizar`. "
                f"Directorio consultado: `{ruta}`. Para otra ruta use `--salida`."
            )
            return datos if conjunto == RESULTADOS else {}
    verificar(datos)
    return datos


def verificar(d):
    s, c, rec = (d[n] for n in INVENTARIO)
    a, cob, q, p = (d[n] for n in RESULTADOS)
    for frame, nombre in [(s, "inventario"), (q, "calidad"), (cob, "cobertura")]:
        if frame.serie.duplicated().any():
            raise ValueError(f"Identificador de serie repetido en {nombre}.")
    elegibles = s.loc[s.motivo.eq("elegible")].set_index("serie")
    if set(elegibles.index) != set(cob.serie) or set(cob.serie) != set(q.serie):
        raise ValueError("Los CSV de inventario, calidad y cobertura contienen series diferentes.")
    claves = ["serie", "muestra", "grupo"]

    def mismas_celdas(t, referencia):
        i = t.set_index(claves, verify_integrity=True).index
        j = referencia.set_index(claves, verify_integrity=True).index
        return i.symmetric_difference(j).empty

    if not mismas_celdas(a, c.loc[c.elegible]) or not mismas_celdas(
        p, c.loc[c.clase.eq("positiva") & c.serie.isin(elegibles.index)]
    ):
        raise ValueError("Las celdas de aplicación o validación discrepan del inventario.")
    respuestas = a.groupby(["serie", "estado"]).size().unstack(fill_value=0)
    esperado = cob.set_index("serie")[RESPUESTAS].sort_index()
    if not respuestas.reindex(index=esperado.index, columns=RESPUESTAS, fill_value=0).equals(esperado):
        raise ValueError("La cobertura por serie difiere del registro de aplicaciones.")
    pares = np.isfinite(p.regla_mM) & np.isfinite(p.mediana_mM)
    if not pares.equals(p.comun) or not q.set_index("serie").comunes.sort_index().equals(
        p.groupby("serie").comun.sum().sort_index()
    ):
        raise ValueError("El denominador de las comparaciones pareadas es inconsistente.")
    if not np.allclose(
        p.error_regla_mM, (p.regla_mM - p.verdad_mM).abs(), equal_nan=True
    ) or not np.allclose(p.error_mediana_mM, (p.mediana_mM - p.verdad_mM).abs(), equal_nan=True):
        raise ValueError("El error registrado difiere de la predicción frente a su medición oculta.")
    resumen = pd.DataFrame(
        [dict(serie=serie, **resumen_error(grupo)) for serie, grupo in p.groupby("serie")]
    ).set_index("serie")
    calidad = q.set_index("serie").reindex(resumen.index)
    for col in (
        "positivos_ocultos",
        "respondidos_regla",
        "respondidos_mediana",
        "comunes",
        "MAE_regla_mM",
        "MAE_mediana_mM",
        "delta_MAE_mM",
    ):
        if not np.allclose(calidad[col], resumen[col], rtol=1e-8, atol=1e-12, equal_nan=True):
            raise ValueError(f"El indicador {col} por serie difiere de las predicciones pareadas.")
    if not (resumen.resultado == calidad.resultado).all():
        raise ValueError("La clasificación de los cambios de MAE difiere de los pares.")
    balance = s.groupby("motivo")[CLASES + ["faltantes_elegibles"]].sum().sort_index()
    reconciliado = rec.set_index("motivo").sort_index()
    if not balance.equals(
        reconciliado[balance.columns]
    ) or not s.motivo.value_counts().sort_index().equals(reconciliado.series):
        raise ValueError("Las categorías y recuentos por motivo no reconcilian con el inventario.")
    if rec.series.sum() != len(s) or len(c) != s[CLASES].sum().sum():
        raise ValueError("La reconciliación experimental no coincide con el mapa.")


def inventario(d, figuras):
    s, c, rec = (d[n] for n in INVENTARIO)
    r = rec.set_index("motivo").reindex(MOTIVOS, fill_value=0)
    tabla(
        r.rename_axis("Etapa").rename(index=MOTIVOS).reset_index(),
        {
            "series": "Series",
            "positiva": "Positivas",
            "cero_medido": "Ceros",
            "no_deteccion": "No detecciones",
            "fuera_diseno": "Fuera de diseño",
            "otra_ausencia": "Otras ausencias",
            "otro_valor": "Otros valores",
            "candidatas_pre_identidad": "Candidatas antes de identidad",
            "faltantes_elegibles": "Elegibles",
        },
    )
    cantidades = [len(s)] + [len(s) - int(r.series.iloc[:i].sum()) for i in range(1, 4)]
    pasos = [
        "Inventario de Ishii",
        "Con mediciones positivas",
        "Con faltantes candidatos",
        "Series elegibles",
    ]
    salidas = ["Sin mediciones positivas", "Sin faltantes candidatos", "Identidad pendiente"]
    fig, ax = grafico("Qué determina la elegibilidad de una serie", 9.6, 4.0)
    ax.axis("off")
    filas = np.linspace(0.90, 0.10, len(pasos))
    for i, (y, label, n) in enumerate(zip(filas, pasos, cantidades)):
        ax.text(
            0.27,
            y,
            f"{label}  ·  {numero(n, 0)}",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=11,
            color="white",
            bbox=dict(boxstyle="round,pad=.55", fc=ESPECIFICA if i == 3 else MEDIDO, ec="none"),
        )
        if i == len(pasos) - 1:
            continue
        medio = (y + filas[i + 1]) / 2
        ax.annotate(
            "",
            xy=(0.27, filas[i + 1] + 0.065),
            xytext=(0.27, y - 0.065),
            xycoords="axes fraction",
            arrowprops=dict(arrowstyle="->", color="#657682"),
        )
        ax.annotate(
            f"{salidas[i]}  ·  {numero(cantidades[i] - cantidades[i + 1], 0)}",
            xy=(0.28, medio),
            xytext=(0.65, medio),
            va="center",
            ha="center",
            xycoords="axes fraction",
            fontsize=10,
            bbox=dict(boxstyle="round,pad=.4", fc="#e8ecf0", ec="none"),
            arrowprops=dict(arrowstyle="<-", color="#657682"),
        )
    figuras.mostrar(
        fig,
        "01_elegibilidad",
        f"Cada paso vertical conserva las series que cumplen el criterio. Las ramas laterales "
        f"indican por qué otras salen del análisis. De {numero(len(s), 0)} series y {numero(len(c), 0)} celdas originales, "
        f"{cantidades[-1]} series reúnen {numero(c.elegible.sum(), 0)} faltantes elegibles.",
    )


def mapas(d, figuras):
    s, c = d["caracterizacion_series"], d["mapa_faltantes"]
    cultivos = c[["muestra", "grupo"]].drop_duplicates().sort_values(["grupo", "muestra"])
    clases = {
        "positiva": ("Positiva", MEDIDO),
        "elegible": ("No detección elegible", "#e3a44d"),
        "no_deteccion": ("No detección restante", "#dce1e7"),
        "cero_medido": ("Cero medido", "#9694b7"),
        "fuera_diseno": ("Fuera del diseño", "#626974"),
        "otra_ausencia": ("Otra ausencia", "#c0a0b3"),
        "otro_valor": ("Otro valor", "#9c6c52"),
    }
    for clave, sub, titulo in [
        ("todas", s, "Disponibilidad de todas las series"),
        ("elegibles", s[s.motivo.eq("elegible")], "Disponibilidad de las series elegibles"),
    ]:
        if sub.empty:
            continue
        v = c[c.serie.isin(sub.serie)].copy()
        v["estado"] = v.clase.mask(v.elegible, "elegible")
        presentes = [k for k in clases if k in set(v.estado)]
        matriz = (
            v.assign(codigo=v.estado.map(dict(zip(presentes, range(len(presentes))))))
            .pivot(index="serie", columns="muestra", values="codigo")
            .loc[sub.sort_values(["positiva", "serie"]).serie, cultivos.muestra]
        )
        fig, ax = grafico(f"{titulo} · {len(sub)} series × {len(cultivos)} cultivos", 11, 5)
        ax.imshow(
            matriz,
            aspect="auto",
            interpolation="nearest",
            cmap=ListedColormap([clases[k][1] for k in presentes]),
            vmin=-0.5,
            vmax=len(presentes) - 0.5,
            rasterized=True,
        )
        ax.set_xticks(
            range(len(cultivos)),
            [f"{m} · {g}" for m, g in cultivos.itertuples(index=False, name=None)],
            rotation=65,
            ha="right",
            fontsize=8,
        )
        ax.set(xlabel="Cultivo · perturbación", ylabel="Series ordenadas por positivos (menor a mayor)")
        ax.legend(
            handles=[Patch(color=clases[k][1], label=clases[k][0]) for k in presentes],
            ncol=3,
            loc="lower center",
            bbox_to_anchor=(0.5, 1),
            frameon=False,
            fontsize=9,
        )
        figuras.mostrar(
            fig,
            f"02_mapa_{clave}",
            f"Cada píxel representa una celda experimental. En este mapa "
            f"{int(v.elegible.sum())} no detecciones cumplen los criterios de imputación.",
        )
    por = c.groupby(["muestra", "grupo"]).elegible.sum().reset_index(name="faltantes")
    gr = por.groupby("grupo").faltantes.agg(cultivos="size", total="sum", promedio="mean").reset_index()
    tabla(
        gr,
        {
            "grupo": "Perturbación",
            "cultivos": "Cultivos",
            "total": "Faltantes elegibles",
            "promedio": "Faltantes por cultivo",
        },
    )
    fig, (ax, bx) = grafico(
        "Concentración de los faltantes y disponibilidad por serie", 12, 4.7, columnas=2
    )
    por = por.sort_values(["faltantes", "muestra"], ascending=[False, True])
    ax.bar(range(len(por)), por.faltantes, color=ESPECIFICA)
    ax.set_xticks(range(len(por)), por.muestra, rotation=90, fontsize=8)
    ax.set(xlabel="Cultivo Ishii", ylabel="Faltantes elegibles", title=f"{len(por)} cultivos")
    dist = s.positiva.value_counts().sort_index()
    bx.bar(dist.index, dist, color=MEDIDO)
    bx.set(
        xlabel="Cultivos con medición positiva",
        ylabel="Número de series",
        title=f"{len(s)} series intracelulares",
    )
    figuras.mostrar(
        fig,
        "02_distribucion",
        "El conteo por cultivo muestra dónde faltan mediciones. "
        "El promedio de la tabla ajusta por el número de cultivos de cada perturbación. "
        "Ambas distribuciones describen disponibilidad experimental y por sí solas no identifican causas biológicas.",
    )


def por_positivos(cob):
    return (
        cob.groupby("positiva")
        .agg(
            series=("serie", "size"),
            faltantes=("faltantes_elegibles", "sum"),
            **{k: (k, "sum") for k in RESPUESTAS},
        )
        .reindex(range(1, 30), fill_value=0)
    )


def cobertura(d, figuras):
    s, cob = d["caracterizacion_series"], d["cobertura_series"]
    cuentas = cob[RESPUESTAS].sum()
    n, nd = int(cuentas.sum()), int(s.no_deteccion.sum())
    t = pd.DataFrame(
        {
            "Resultado": cuentas.index.map(ESTADOS),
            "Celdas": cuentas.values,
            "% de elegibles": 100 * cuentas.values / max(n, 1),
            "% de no detecciones": 100 * cuentas.values / max(nd, 1),
        }
    )
    tabla(t)
    completa = cob.completados.eq(cob.faltantes_elegibles)
    estado = pd.Series(
        np.select([completa, cob.completados.gt(0)], ["Completa", "Parcial"], default="Sin estimación")
    )
    grupos = estado.value_counts().reindex(["Completa", "Parcial", "Sin estimación"], fill_value=0)
    fig, (ax, bx) = grafico(
        "Cobertura de celdas y grado de completitud de las series", 11, 3.8, columnas=2
    )
    ax.barh(t.Resultado, t.Celdas, color=list(COLORES.values()))
    ax.bar_label(ax.containers[0], padding=3)
    ax.set(xlabel=f"Celdas de {n} faltantes elegibles", xlim=(0, max(1, cuentas.max()) * 1.19))
    bx.barh(grupos.index, grupos, color=[ESPECIFICA, "#6c9ca4", ABSTENCION])
    bx.bar_label(bx.containers[0], padding=3)
    bx.set(xlabel=f"Series de {len(cob)} elegibles", xlim=(0, max(1, grupos.max()) * 1.22))
    figuras.mostrar(
        fig,
        "03_cobertura",
        f"Se estimaron {int(cob.completados.sum())}/{n} faltantes elegibles "
        f"({numero(100 * cob.completados.sum() / max(n, 1), 1)} % de los elegibles y {numero(100 * cob.completados.sum() / max(nd, 1), 1)} % de las {numero(nd, 0)} no detecciones originales). "
        "Una serie completa puede contener sustituciones por mediana.",
    )


def disponibilidad(d, figuras):
    cob = d["cobertura_series"]
    v = por_positivos(cob)
    g = (
        cob.groupby("tramo")
        .agg(
            series=("serie", "size"),
            faltantes=("faltantes_elegibles", "sum"),
            **{k: (k, "sum") for k in RESPUESTAS},
        )
        .reindex(TRAMOS, fill_value=0)
    )
    for t, nombre in [(g, "tramos"), (v, "positivos")]:
        tramos = nombre == "tramos"
        frac = t[RESPUESTAS].div(t.faltantes.replace(0, np.nan), axis=0)
        fig, ax = grafico("Destino de los faltantes según las mediciones positivas disponibles", 11, 4.8)
        base = np.zeros(len(t))
        for col, trama in zip(RESPUESTAS, ["", "//", ".."]):
            vals = frac[col].fillna(0).to_numpy()
            ax.bar(
                range(len(t)),
                vals,
                bottom=base,
                color=COLORES[col],
                label=ESTADOS[col],
                hatch=trama,
                edgecolor="white",
                linewidth=0.5,
                width=0.70 if tramos else 0.86,
            )
            if tramos:
                for i, valor in enumerate(vals):
                    if valor >= 0.085:
                        ax.text(
                            i,
                            base[i] + valor / 2,
                            f"{numero(valor * 100, 1)} %\n{numero(t.iloc[i][col], 0)}",
                            ha="center",
                            va="center",
                            fontsize=10,
                            weight="bold",
                            bbox=dict(
                                boxstyle="round,pad=.2", facecolor="white", alpha=0.94, edgecolor="none"
                            ),
                        )
            base += vals
        for i, n in enumerate(t.faltantes):
            if n == 0:
                ax.text(i, 0.03, "×", ha="center", color=ABSTENCION)
        if tramos:
            xticks = [
                f"{idx} positivos\n{int(row.series)} series · {numero(row.faltantes, 0)} faltantes"
                for idx, row in t.iterrows()
            ]
            xlabel = "Cultivos con una medición positiva por serie"
        else:
            xticks = [f"{idx}\n{int(row.series)}\n{int(row.faltantes)}" for idx, row in t.iterrows()]
            xlabel = "Filas de etiquetas: cultivos positivos, series y faltantes (de arriba abajo)"
        ax.set_xticks(range(len(t)), xticks, fontsize=9 if tramos else 8)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set(xlabel=xlabel, ylabel="Porcentaje de los faltantes del grupo", ylim=(0, 1.01))
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3, frameon=False)
        figuras.mostrar(
            fig,
            "04_cobertura_" + nombre,
            "Cada barra distribuye todos los faltantes de su grupo. "
            "La tabla detalla también los segmentos pequeños. Una cruz identifica un grupo sin series.",
        )
        tabla(
            t.rename(columns=ESTADOS).rename_axis("Cultivos positivos").reset_index(),
            {"series": "Series", "faltantes": "Faltantes elegibles"},
        )
    t = g.iloc[0]
    texto(
        f"Con 1–5 positivos hubo {int(t.estimacion_especifica)} estimaciones específicas y "
        f"{int(t.sustitucion_general)} medianas entre {int(t.faltantes)} faltantes. Los tramos resumen este panel experimental."
    )


def metodos(d, figuras, mostrar_todas=False):
    a, cob = d["aplicaciones"], d["cobertura_series"]
    usos = a[a.metodo.notna()].merge(cob[["serie", "tramo"]], on="serie", validate="many_to_one")
    m = (
        usos.groupby("metodo")
        .agg(celdas=("muestra", "size"), series=("serie", "nunique"))
        .reindex(METODOS, fill_value=0)
    )
    especificas = usos.estado.eq("estimacion_especifica")
    m["% de imputadas"] = 100 * m.celdas / max(len(usos), 1)
    m["% de específicas"] = 100 * m.celdas.where(m.index != "mediana") / max(especificas.sum(), 1)
    if "prioridad" in usos and usos.prioridad.notna().all():
        roles = usos.groupby(["serie", "metodo"]).prioridad.min()
        m["celdas como respaldo"] = (
            usos.prioridad.gt(1).groupby(usos.metodo).sum().reindex(m.index, fill_value=0)
        )
        m["series solo como respaldo"] = (
            roles.gt(1).groupby(level="metodo").sum().reindex(m.index, fill_value=0)
        )
        roles_serie = (
            usos.assign(rol=np.where(usos.prioridad.eq(1), "principal", "respaldo"))
            .drop_duplicates(["serie", "metodo", "rol"])
            .assign(etiqueta=lambda x: x.metodo.map(METODOS) + " (" + x.rol + ")")
            .groupby("serie")
            .etiqueta.agg(", ".join)
        )
    else:
        roles_serie = pd.Series(dtype="object")
        texto(
            "La exportación carece de la prioridad aplicada. El número de series en que un método actuó solo como respaldo queda indeterminado. El generador actual guarda esa prioridad en aplicaciones.csv."
        )
    tabla(m.rename(index=METODOS).rename_axis("Método").reset_index())
    tr = pd.crosstab(usos.tramo, usos.metodo).reindex(index=TRAMOS, columns=METODOS, fill_value=0)
    tabla(tr.rename(columns=METODOS).rename_axis("Cultivos positivos").reset_index())
    fig, (ax, bx) = grafico("Métodos utilizados para completar concentraciones", 11.2, 4.2, columnas=2)
    for eje, subset, denominador, titulo in [
        (ax, m, len(usos), "Todas las imputaciones"),
        (bx, m.drop(index="mediana"), int(especificas.sum()), "Solo estimaciones con predictores"),
    ]:
        orden = subset.sort_values("celdas", ascending=True)
        barras = eje.barh(
            [METODOS[k] for k in orden.index], orden.celdas, color=[COLOR_METODO[k] for k in orden.index]
        )
        rotulos = [
            f"{numero(n, 0)} · {numero(100 * n / denominador, 1)} %" if denominador else str(n)
            for n in orden.celdas
        ]
        eje.bar_label(barras, labels=rotulos, padding=4, fontsize=9)
        eje.set(
            title=titulo,
            xlabel=f"Concentraciones (n = {numero(denominador, 0)})",
            xlim=(0, max(1, orden.celdas.max()) * 1.43),
        )
    figuras.mostrar(
        fig,
        "05_metodos",
        "Una celda tiene un solo método aplicado. La tabla cuenta además las series en que intervino cada método. "
        "Las participaciones por serie pueden superponerse. La frecuencia depende de la disponibilidad y de las reglas de selección.",
    )
    perfil = (
        pd.crosstab(usos.serie, usos.metodo)
        .reindex(columns=METODOS, fill_value=0)
        .rename(columns=METODOS)
    )
    detalle = cob.set_index("serie")[
        ["nombre", "positiva", "faltantes_elegibles", "completados", "abstencion"]
    ].join(perfil)
    detalle[list(METODOS.values())] = detalle[list(METODOS.values())].fillna(0).astype(int)
    detalle["Roles aplicados"] = roles_serie.reindex(detalle.index)
    detalle = detalle.rename_axis("Serie").reset_index().sort_values(["nombre", "Serie"])
    tabla(detalle if mostrar_todas else detalle.head(12))
    texto(
        f"El detalle contiene {len(detalle)} series. Active `MOSTRAR_TODAS` para imprimirlo completo. "
        "Un cero corresponde a un método sin aplicaciones definitivas en esa serie."
    )
    return detalle


def abstenciones(d, figuras, mostrar_todas=False):
    a, cob = d["aplicaciones"], d["cobertura_series"]
    v = a[a.estado.eq("abstencion")].merge(cob[["serie", "nombre", "tramo"]], on="serie")
    motivos = {
        "sin_regla_admisible": "Sin regla admisible",
        "sin_opcion_aplicable": "Regla sin opción aplicable",
    }
    t = pd.crosstab(v.tramo, v.motivo).reindex(
        index=TRAMOS, columns=list(dict.fromkeys([*motivos, *v.motivo.dropna()])), fill_value=0
    )
    tabla(t.rename(columns=motivos).rename_axis("Cultivos positivos").reset_index())
    por = (
        v.groupby(["serie", "nombre", "motivo"])
        .size()
        .rename("Celdas")
        .reset_index()
        .sort_values(["Celdas", "serie"], ascending=[False, True])
    )
    tabla(por if mostrar_todas else por.head(12))
    fig, ax = grafico("Por qué quedaron faltantes elegibles sin estimar", 8, 3.8)
    base = np.zeros(len(t))
    for i, c in enumerate(t):
        ax.bar(
            t.index,
            t[c],
            bottom=base,
            label=motivos.get(c, c),
            color=[ABSTENCION, "#484d58", "#b3ada5"][i % 3],
        )
        base += t[c].to_numpy()
    for i, n in enumerate(t.sum(axis=1)):
        ax.annotate(
            numero(n, 0), (i, n), xytext=(0, 5), textcoords="offset points", ha="center", fontsize=10
        )
    ax.set(
        xlabel="Cultivos positivos por serie",
        ylabel="Celdas sin estimación",
        ylim=(0, max(1, t.sum(axis=1).max()) * 1.18),
    )
    ax.legend(frameon=False)
    figuras.mostrar(
        fig,
        "06_abstenciones",
        f"Hubo {len(v)} abstenciones en {v.serie.nunique()} series. "
        "El registro distingue si existía una regla aplicable en general. Para atribuir un descarte a cobertura, "
        "donantes o colinealidad hace falta consultar la selección interna de esa serie.",
    )


NIVELES = {
    "mejora": "Menor MAE",
    "empate": "Equivalente",
    "deterioro": "Mayor MAE",
    "sin_comparacion": "Sin comparación",
}


def calidad(d, figuras, mostrar_todas=False):
    q, p = d["calidad_series"].copy(), d["predicciones_pareadas"]
    q["delta_relativo_pct"] = -q.mejora_pct
    grupos = {"Todas las elegibles": q, "Con imputación definitiva": q[q.completados.gt(0)]}
    tabla(
        pd.DataFrame(
            [
                {
                    "Conjunto": nom,
                    "Series": len(t),
                    "Ocultadas": t.positivos_ocultos.sum(),
                    "Predicciones regla": t.respondidos_regla.sum(),
                    "Predicciones mediana": t.respondidos_mediana.sum(),
                    "Pares": t.comunes.sum(),
                    **t.resultado.value_counts().reindex(NIVELES, fill_value=0).rename(index=NIVELES),
                }
                for nom, t in grupos.items()
            ]
        )
    )
    por = []
    for tramo in TRAMOS:
        sub = q[q.tramo.eq(tramo)]
        z = resumen_error(p[p.serie.isin(sub.serie)])
        por.append(
            {
                "Positivos": tramo,
                "Series": len(sub),
                "Pares": z["comunes"],
                "MAE regla (mM)": z["MAE_regla_mM"],
                "MAE mediana (mM)": z["MAE_mediana_mM"],
                **sub.resultado.value_counts().reindex(NIVELES, fill_value=0).rename(index=NIVELES),
            }
        )
    tabla(pd.DataFrame(por))
    vals = q[q.comunes.gt(0)].sort_values(["delta_MAE_mM", "serie"])
    cols = [
        "serie",
        "nombre",
        "positiva",
        "comunes",
        "MAE_regla_mM",
        "MAE_mediana_mM",
        "delta_MAE_mM",
        "delta_relativo_pct",
        "resultado",
    ]
    tabla(
        q[cols]
        if mostrar_todas
        else pd.concat([vals.head(4), vals.tail(4)]).drop_duplicates("serie")[cols]
    )
    if vals.empty:
        texto("Ninguna serie tiene un par evaluable. Las diferencias de MAE quedan sin estimar.")
        return
    fig, (ax, bx) = grafico(
        "Diferencia de MAE entre regla y mediana en las mismas mediciones", 12, 4.4, columnas=2
    )
    for eje in (ax, bx):
        for estado, color, marca in [
            ("mejora", MEJORA, "v"),
            ("empate", ABSTENCION, "o"),
            ("deterioro", DETERIORO, "^"),
        ]:
            ids = np.flatnonzero(vals.resultado.eq(estado))
            eje.scatter(
                ids, vals.iloc[ids].delta_MAE_mM, s=18, color=color, marker=marca, label=NIVELES[estado]
            )
        eje.axhline(0, color="#43474e", lw=0.9)
        eje.set(
            xlabel=f"Serie ordenada ({len(vals)} comparables)", ylabel="MAE regla − MAE mediana (mM)"
        )
    ax.set_title("Rango completo")
    ax.legend(frameon=False, fontsize=8)
    lim = vals.delta_MAE_mM.abs().quantile(0.9)
    if lim > 0:
        bx.set_ylim(-1.05 * lim, 1.05 * lim)
    bx.set_title("Ampliación central · percentil 90 de |diferencia|")
    figuras.mostrar(
        fig,
        "07_mae_pareado",
        "Cada punto resume una serie en sus propios pares. Debajo de cero la regla "
        "reduce el MAE. El panel izquierdo conserva los extremos y el derecho amplía la zona central. "
        "El porcentaje se calcula respecto de la mediana y queda indefinido si su MAE es cero.",
    )

    extremos = pd.concat(
        [vals[vals.resultado.eq("mejora")].head(4), vals[vals.resultado.eq("deterioro")].tail(4)]
    )
    if not extremos.empty:
        from textwrap import shorten

        fig, (ax, bx) = grafico(
            "Series con mayor cambio absoluto y distribución del cambio relativo", 12, 5, columnas=2
        )
        colores = np.where(extremos.delta_MAE_mM < 0, MEJORA, DETERIORO)
        ax.barh(range(len(extremos)), extremos.delta_MAE_mM, color=colores, height=0.63)
        ax.set_xscale("symlog", linthresh=0.02)
        ax.axvline(0, color="#43474e", lw=0.9)
        ax.set_yticks(
            range(len(extremos)), [shorten(str(n), width=36, placeholder="…") for n in extremos.nombre]
        )
        ax.invert_yaxis()
        ax.set(xlabel="Diferencia de MAE (mM, escala simétrica log)", title="Menor MAE ← 0 → Mayor MAE")
        relativos = (
            vals.delta_relativo_pct.replace([np.inf, -np.inf], np.nan).dropna().sort_values().to_numpy()
        )
        if len(relativos):
            bx.step(
                relativos, np.arange(1, len(relativos) + 1) / len(relativos), where="post", color=MEDIDO
            )
            bx.set_xscale("symlog", linthresh=10)
            bx.yaxis.set_major_formatter(PercentFormatter(1))
            bx.axvline(0, color="#43474e", lw=0.9, ls="--")
            bx.set(
                xlabel="Cambio relativo del MAE (%, escala simétrica log)",
                ylabel="Fracción acumulada de series",
                title=f"MAE de referencia positivo · {len(relativos)} series",
                ylim=(0, 1.03),
            )
        else:
            bx.text(
                0.5,
                0.5,
                "Sin referencia positiva para calcular porcentajes",
                ha="center",
                transform=bx.transAxes,
                wrap=True,
            )
            bx.axis("off")
        figuras.mostrar(
            fig,
            "07_series_influyentes",
            "Las barras identifican hasta cuatro mejoras y cuatro deterioros. "
            "El signo indica qué método obtuvo menor error y las tablas conservan la magnitud exacta. "
            "A la derecha, la altura indica la proporción de series por debajo de cada cambio relativo. "
            "Una referencia muy pequeña puede generar porcentajes grandes.",
        )


def escenarios(p, q):
    out = sensibilidad(p)
    hay_trietanolamina = (p.trietanolamina & p.comun).any()
    if not hay_trietanolamina:
        out = out[out.escenario.eq("todas")].copy()
    mejoras = q[q.resultado.eq("mejora")].sort_values(["delta_MAE_mM", "serie"])
    if mejoras.empty:
        return out, None
    mejor = mejoras.iloc[0]
    resto = p[p.serie.ne(mejor.serie)]
    row = sensibilidad(resto).iloc[0].copy()
    row["escenario"] = "sin_mayor_mejora"
    row["pares_excluidos"] = int(p.comun.sum()) - row["comunes"]
    if not hay_trietanolamina or bool(mejor.trietanolamina):
        return pd.concat([out, pd.DataFrame([row])], ignore_index=True), mejor
    complemento = sensibilidad(resto.loc[~resto.trietanolamina]).iloc[0].copy()
    complemento["escenario"] = "sin_trietanolamina_ni_mayor_mejora"
    complemento["pares_excluidos"] = int(p.comun.sum()) - complemento["comunes"]
    return pd.concat([out, pd.DataFrame([row, complemento])], ignore_index=True), mejor


def extremos(d, figuras):
    p, q = d["predicciones_pareadas"], d["calidad_series"]
    t = p[p.trietanolamina]
    pares = t[t.comun].copy()
    if not pares.empty:
        extremo = pares.loc[pares.error_regla_mM.idxmax()]
        bloques = pd.DataFrame([dict(bloque=b, **resumen_error(g)) for b, g in t.groupby("bloque")])
        tabla(bloques[["bloque", "positivos_ocultos", "comunes", "MAE_regla_mM", "MAE_mediana_mM"]])
        tabla(
            extremo[
                [
                    "muestra",
                    "grupo",
                    "bloque",
                    "configuracion",
                    "verdad_mM",
                    "regla_mM",
                    "mediana_mM",
                    "error_regla_mM",
                ]
            ]
            .to_frame()
            .T
        )
        fig, (ax, bx) = grafico("Trietanolamina en validación externa", 11, 4.4, columnas=2)
        for col, n, c, m in [
            ("MAE_regla_mM", "Regla", ESPECIFICA, "o"),
            ("MAE_mediana_mM", "Mediana", MEDIANA, "s"),
        ]:
            ax.plot(bloques.bloque, bloques[col], color=c, marker=m, label=n)
        # symlog conserva también los ceros exactos.
        ax.set_yscale("symlog", linthresh=0.001)
        ax.set(xlabel="Bloque externo", ylabel="MAE (mM, escala simétrica log)", xticks=bloques.bloque)
        ax.legend(frameon=False)
        valores = extremo[["verdad_mM", "regla_mM", "mediana_mM"]].astype(float)
        bx.scatter(["Experimental", "Regla", "Mediana"], valores, c=[MEDIDO, ESPECIFICA, MEDIANA], s=55)
        if (valores > 0).all():
            bx.set_yscale("log")
        bx.set(
            ylabel="Concentración (mM, escala logarítmica)"
            if bx.get_yscale() == "log"
            else "Concentración (mM)",
            title=f"Medición reservada · {extremo.muestra}",
        )
        for i, valor in enumerate(valores):
            bx.annotate(
                numero(valor, 3),
                (i, valor),
                xytext=(0, 8),
                textcoords="offset points",
                ha="center",
                fontsize=9,
            )
        bx.margins(x=0.22, y=0.21)
        figuras.mostrar(
            fig,
            "08_trietanolamina",
            f"En el bloque {extremo.bloque}, {extremo.configuracion} produjo "
            f"{numero(extremo.regla_mM)} mM frente a {numero(extremo.verdad_mM)} mM medidos. "
            "Es un error sobre una concentración conocida que se ocultó durante la validación.",
        )
        sop = extremo.get("soporte_predictores")
        if isinstance(sop, str) and json.loads(sop):
            det = (
                pd.DataFrame.from_dict(json.loads(sop), orient="index")
                .rename_axis("Predictor")
                .reset_index()
            )
            tabla(det)
            texto(
                f"{int(det.en_rango.eq(False).sum())} de {len(det)} predictores quedaron fuera del intervalo "
                "mínimo–máximo de los donantes de entrenamiento de ese bloque. Es evidencia sobre el soporte del modelo."
            )
        else:
            texto(
                "Este CSV no registra rangos de donantes del bloque. El tamaño del error, por sí solo, no permite confirmar extrapolación en un predictor."
            )
    else:
        texto(
            "La exportación no contiene pares de trietanolamina. No se puede identificar una predicción extrema de esta serie."
        )
    e, mejor = escenarios(p, q)
    etiquetas = {
        "todas": "Todas (principal)",
        "sin_prediccion_extrema_trietanolamina": "Sin una celda de trietanolamina",
        "sin_trietanolamina": "Sin la serie de trietanolamina",
        "sin_mayor_mejora": "Sin la serie de mayor mejora",
        "sin_trietanolamina_ni_mayor_mejora": "Sin ambas series influyentes",
    }
    tabla(
        e[
            [
                "escenario",
                "comunes",
                "series_comparables",
                "pares_excluidos",
                "MAE_regla_mM",
                "MAE_mediana_mM",
                "MAE_macro_regla_mM",
                "MAE_macro_mediana_mM",
            ]
        ].assign(escenario=e.escenario.map(etiquetas))
    )
    fig, axs = grafico("Sensibilidad del MAE a casos influyentes", 12, 4.4, columnas=2, sharey=True)
    for ax, tipo, pref in zip(
        axs, ["Micro · igual peso por celda", "Macro · igual peso por serie"], ["MAE_", "MAE_macro_"]
    ):
        for met, color, marca in [("regla", ESPECIFICA, "o"), ("mediana", MEDIANA, "s")]:
            ax.scatter(
                e[pref + met + "_mM"],
                np.arange(len(e)) + (0.10 if met == "regla" else -0.10),
                marker=marca,
                s=45,
                color=color,
                label=met.capitalize(),
            )
        ax.set_yticks(range(len(e)), e.escenario.map(etiquetas))
        ax.set(xlabel="MAE (mM)", title=tipo)
        ax.grid(axis="x", alpha=0.2)
    axs[0].invert_yaxis()
    axs[-1].legend(frameon=False)
    figuras.mostrar(
        fig,
        "08_sensibilidad",
        "La primera fila conserva todos los pares y es el resultado principal. "
        "Los demás escenarios retiran observaciones retrospectivamente, sin volver a ajustar modelos.",
    )
    if mejor is not None:
        texto(
            f"El análisis de las mejoras excluye {mejor.nombre} (`{mejor.serie}`), la serie con mayor reducción "
            f"absoluta del MAE ({numero(-mejor.delta_MAE_mM)} mM)."
        )
    return e


def sintesis(d):
    s, cob, q, p, a = (
        d[n]
        for n in [
            "caracterizacion_series",
            "cobertura_series",
            "calidad_series",
            "predicciones_pareadas",
            "aplicaciones",
        ]
    )
    n = len(a)
    r = resumen_error(p)
    imp = cob.completados.sum()
    micro_macro = sensibilidad(p).iloc[0]
    return pd.DataFrame(
        [
            ("Inventario", "Series intracelulares de Ishii", len(s), "series"),
            ("Inventario", "Mediciones positivas", s.positiva.sum(), "celdas"),
            ("Inventario", "No detecciones", s.no_deteccion.sum(), "celdas"),
            ("Inventario", "Series elegibles", len(cob), "series"),
            ("Inventario", "Faltantes elegibles", n, "celdas"),
            ("Aplicación", "Series con al menos una imputación", cob.completados.gt(0).sum(), "series"),
            *[("Aplicación", ESTADOS[k], cob[k].sum(), "celdas elegibles") for k in RESPUESTAS],
            ("Aplicación", "Imputadas / elegibles", 100 * imp / max(n, 1), "%"),
            ("Aplicación", "Imputadas / no detecciones", 100 * imp / max(s.no_deteccion.sum(), 1), "%"),
            ("Validación", "Positivos ocultados", len(p), "mediciones"),
            ("Validación", "Pares regla–mediana", r["comunes"], "pares"),
            ("Validación", "Series con comparación", q.comunes.gt(0).sum(), "series"),
            ("Validación", "MAE micro de la regla", r["MAE_regla_mM"], "mM"),
            ("Validación", "MAE micro de la mediana", r["MAE_mediana_mM"], "mM"),
            ("Validación", "MAE macro de la regla", micro_macro.MAE_macro_regla_mM, "mM"),
            ("Validación", "MAE macro de la mediana", micro_macro.MAE_macro_mediana_mM, "mM"),
            *[
                ("Validación", nombre, q.resultado.eq(k).sum(), "series elegibles")
                for k, nombre in NIVELES.items()
            ],
        ],
        columns=["Bloque", "Indicador", "Valor", "Unidad"],
    )


def discusion(d):
    s, c, q, p, a = (
        d[n]
        for n in [
            "caracterizacion_series",
            "cobertura_series",
            "calidad_series",
            "predicciones_pareadas",
            "aplicaciones",
        ]
    )
    specific = a[a.estado.eq("estimacion_especifica")]
    m = specific.metodo.value_counts()
    r = resumen_error(p)
    escaso = c[c.tramo.eq("1-5")]
    texto(
        f"**Disponibilidad y alcance.** {s.motivo.eq('sin_positivos').sum()} series carecen de mediciones positivas. "
        f"De {len(a)} faltantes elegibles se estimaron {int(c.completados.sum())}, incluidos {len(specific)} con predictores. "
        f"En el tramo de 1–5 positivos solo {int(escaso.estimacion_especifica.sum())} respuestas fueron específicas."
    )
    lider = METODOS.get(m.index[0], m.index[0]) if len(m) else "ninguno"
    texto(
        f"**Métodos y referencia.** Entre estimaciones específicas predominó {lider} "
        f"({int(m.iloc[0]) if len(m) else 0}/{len(specific)}). La mediana se aplicó a {int(c.sustitucion_general.sum())} faltantes. "
        f"En las mediciones ocultadas la regla redujo el MAE de {q.resultado.eq('mejora').sum()} series, "
        f"lo igualó en {q.resultado.eq('empate').sum()} y lo elevó en {q.resultado.eq('deterioro').sum()}. "
        "La mediana ofrece una referencia competitiva en los dos últimos grupos."
    )
    texto(
        f"**Cobertura y precisión.** El MAE micro de la regla fue {numero(r['MAE_regla_mM'], 4)} mM y el de la mediana "
        f"{numero(r['MAE_mediana_mM'], 4)} mM en {r['comunes']} pares. Una regla puede cubrir más cultivos y sufrir un error "
        "grande en un subconjunto. El caso de trietanolamina permite evaluar esa influencia por separado."
    )
    texto(
        "**Límites de interpretación.** El soporte fuera del rango observado puede amplificar una predicción al invertir el logaritmo. "
        "Que el patrón se deba a la perturbación o al proceso analítico exige evidencia independiente. Las no detecciones reales "
        "carecen de concentración de referencia. Los errores de validación describen positivos ocultados."
    )
