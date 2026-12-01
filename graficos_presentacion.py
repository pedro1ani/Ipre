"""Regenerar las cinco figuras de la presentación con los resultados de Ishii."""
import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd

from protocolo.graficos_resumen import numero


RAIZ = Path(__file__).resolve().parent
DOCS = RAIZ / "docs"
RESUMENES = ("tres_predictores.csv", "validacion.csv", "huecos.csv")
PRUEBAS = {
    "perturbacion": "Perturbación",
    "serie": "Serie",
    "patrones": "Perturbación\ncon patrón",
    "serie_con_patrones": "Serie\ncon patrón",
}
ESTADOS = {
    "estimacion_con_soporte": "Datos del cultivo",
    "sustitucion_general": "Mediana",
    "abstencion": "Pendiente",
}
MODELOS = ("M5/KNN3", "M5/Bayes", "M5/Iterativo")
TINTA, VERDE, OCRE, GRIS = "#142f37", "#006c65", "#ad562d", "#8c9e9e"


def marco(titulo, unidad, pie):
    fig, eje = plt.subplots(figsize=(9.2, 5.1))
    fig.subplots_adjust(left=.12, right=.98, bottom=.26, top=.84)
    fig.suptitle(titulo, x=.07, y=.97, ha="left", color=TINTA,
                 fontsize=17, weight="bold")
    eje.set_ylabel(unidad, color=TINTA, labelpad=8)
    eje.spines[["top", "right", "left"]].set_visible(False)
    eje.spines["bottom"].set_color("#b8c6c3")
    eje.grid(axis="y", color="#d7deda", linewidth=.8)
    eje.set_axisbelow(True)
    eje.tick_params(axis="both", length=0, labelcolor=TINTA, pad=5)
    fig.text(.07, .045, pie, color="#4f6467", fontsize=10)
    return fig, eje


def rotular(eje, barras, decimales=0, sufijo=""):
    etiquetas = [numero(b.get_height(), decimales) + sufijo
                 if np.isfinite(b.get_height()) else "" for b in barras]
    eje.bar_label(barras, labels=etiquetas, padding=3, color=TINTA, weight="bold")


def barras_simples(eje, etiquetas, valores, colores):
    rotular(eje, eje.bar(etiquetas, valores, width=.57, color=colores))
    eje.set_ylim(0, max(1, max(valores)) * 1.17)
    eje.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))


def panel_ishii(inventario):
    valores = [len(inventario), inventario.n_30.ge(10).sum(),
               inventario.decision.eq("candidato_preliminar").sum()]
    fig, eje = marco("Selección de señales de Ishii", "Número de señales",
                     "La inclusión considera identidad, disponibilidad por perturbación y variación.")
    barras_simples(eje, ["Registradas", "Con ≥10 mediciones", "Incluidas"],
                   valores, [GRIS, "#80b9a5", VERDE])
    return fig


def seleccion_tres(tabla):
    fila = tabla.set_index(["objetivo", "controles_exigidos"], verify_integrity=True).loc[("Todos", 32)]
    fig, eje = marco("KNN con tres metabolitos predictores", "MAE por perturbación (mM)",
                     f"{numero(fila.n)} mediciones comunes. El control exige respuesta de al menos 32 de 40 paneles al azar.")
    x = np.arange(2)
    for seleccion, nombre, color, offset in [
        ("Spearman", "Tres por Spearman", VERDE, -.18),
        ("control", "Tres al azar", OCRE, .18),
    ]:
        valores = [fila[f"MAE_{seleccion}_{d}"] for d in ("E", "S")]
        rotular(eje, eje.bar(x + offset, valores, .36, label=nombre, color=color), 3)
    eje.set_xticks(x, ["Perturbaciones reservadas", "Series reservadas"])
    eje.yaxis.set_major_formatter(FuncFormatter(lambda v, _: numero(v, 2)))
    eje.set_ylim(bottom=0, top=eje.get_ylim()[1] * 1.11)
    eje.legend(loc="upper center", bbox_to_anchor=(.5, -.15), ncol=2, frameon=False)
    return fig


def validacion_regla(tabla):
    datos = tabla.loc[tabla.clave.eq("Regla/final")].set_index("prueba", verify_integrity=True).loc[list(PRUEBAS)]
    fig, eje = marco("Disponibilidad y acierto de la regla de imputación", "Porcentaje",
                     "Disponibilidad sobre los intentos. Acierto entre los intervalos emitidos, con un voto por casilla.")
    x = np.arange(len(datos))
    for campo, nombre, color, offset in [
        ("cobertura_eventos", "Intentos con predicción", VERDE, -.18),
        ("cobertura_empirica90", "Intervalos que incluyeron la medición", OCRE, .18),
    ]:
        rotular(eje, eje.bar(x + offset, datos[campo] * 100, .36, label=nombre, color=color), 1, " %")
    eje.set_xticks(x, list(PRUEBAS.values()))
    eje.set_ylim(0, 108)
    eje.set_yticks(range(0, 101, 20))
    eje.legend(loc="upper center", bbox_to_anchor=(.5, -.19), ncol=2, frameon=False)
    eje.set_title("Intervalos con nivel nominal del 90 %", loc="left", fontsize=11, color=TINTA)
    return fig


def huecos_reales(cruce):
    conteos = cruce.groupby("estado", dropna=False).casillas.sum()
    if not conteos.index.isin(ESTADOS).all():
        raise ValueError("Hay estados finales sin representar en la figura de huecos.")
    valores = conteos.reindex(ESTADOS, fill_value=0)
    fig, eje = marco(f"Destino de los {numero(valores.sum())} huecos reales de Ishii", "Número de huecos",
                     "Datos del cultivo indica una estimación específica. Mediana usa los cultivos de entrenamiento.")
    barras_simples(eje, list(ESTADOS.values()), valores, [VERDE, OCRE, GRIS])
    return fig


def aporte_proteinas(tabla):
    # Misma figura de fase3.informe, a partir de los seis contrastes agregados M5 frente a M1.
    datos = tabla.set_index(["prueba", "modelo"], verify_integrity=True)
    fig, ejes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for eje, prueba in zip(ejes, ("perturbacion", "serie")):
        for i, (modelo, color) in enumerate(zip(MODELOS, ("#06696b", "#a64924", "#465799"))):
            fila = datos.loc[(prueba, modelo)]
            eje.plot([fila.IC95_grupos_inf, fila.IC95_grupos_sup], [i, i], lw=3, color=color)
            eje.scatter(fila.delta_grupos_mM, i, color=color, zorder=3)
        eje.axvline(0, color="#666", ls="--", lw=1)
        eje.set(title=prueba.capitalize(), xlabel="Cambio de MAE por grupo (mM)",
                yticks=range(len(MODELOS)), yticklabels=[m.split("/")[1] for m in MODELOS])
        eje.invert_yaxis()
    fig.suptitle("Añadir proteínas a los mismos metabolitos · negativo = menor error")
    return fig


def generar(destino=DOCS, estudio=None):
    """Crear los PNG desde el resumen público o desde la salida de una ejecución de fase 3."""
    destino.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destino) as temporal:
        salida = Path(temporal)
        tablas = DOCS / "resultados"
        if estudio is not None:
            tablas = salida / "resultados"
            tablas.mkdir()
            for nombre in RESUMENES:
                copyfile(estudio / "resumen" / nombre, tablas / nombre)
            pares = pd.read_csv(estudio / "ablation_paired.csv", dtype=str)
            filas = (pares.contraste.eq("agregar_prot_seleccion") & pares.objetivo.eq("todos")
                     & pares.prueba.isin(["perturbacion", "serie"]) & pares.modelo.isin(MODELOS))
            campos = ["prueba", "modelo", "delta_grupos_mM", "IC95_grupos_inf", "IC95_grupos_sup"]
            pares.loc[filas, campos].to_csv(tablas / "aporte_proteinas.csv", index=False)

        fuentes = [
            (panel_ishii, RAIZ / "protocolo/resultados/inventario.csv"),
            (seleccion_tres, tablas / "tres_predictores.csv"),
            (validacion_regla, tablas / "validacion.csv"),
            (huecos_reales, tablas / "huecos.csv"),
            (aporte_proteinas, tablas / "aporte_proteinas.csv"),
        ]
        for dibujar, fuente in fuentes:
            figura = dibujar(pd.read_csv(fuente))
            try:
                figura.savefig(salida / f"{dibujar.__name__}.png", dpi=155)
            finally:
                plt.close(figura)
        # Publicar solo cuando las cinco figuras y sus tablas se hayan podido generar.
        for archivo in sorted(salida.rglob("*")):
            if archivo.is_file():
                ruta = destino / archivo.relative_to(salida)
                ruta.parent.mkdir(exist_ok=True)
                archivo.replace(ruta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destino", type=Path, default=DOCS, help="Directorio para las figuras (por defecto, docs/).")
    parser.add_argument("--estudio", type=Path, help="Directorio aporte_datos de fase 3. Exporta también las tablas de las figuras.")
    args = parser.parse_args()
    generar(args.destino, args.estudio)
    print(f"Cinco figuras de la presentación en {args.destino.resolve()}")
