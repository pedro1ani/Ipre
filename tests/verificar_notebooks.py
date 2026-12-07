"""Ejecuta los dos cuadernos en kernels nuevos. Reutiliza el caso individual para la prueba global."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import nbformat
from nbclient import NotebookClient
import pandas as pd

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from ipre.analisis_global import ESTADOS, caracterizar, cobertura, pareadas, resumen_error
from ipre.matriz import Base


def ejecutar(nombre, parametros=""):
    ruta = RAIZ / "notebooks" / f"{nombre}.ipynb"
    cuaderno = nbformat.read(ruta, as_version=4)
    nbformat.validate(cuaderno)
    if any(c.get("outputs") or c.get("execution_count") is not None for c in cuaderno.cells):
        raise AssertionError(f"{nombre} contiene resultados guardados")
    configuracion = next(c for c in cuaderno.cells if c.id == "parametros")
    configuracion.source += "\nEXPORTAR = False\n" + parametros
    NotebookClient(
        cuaderno, timeout=720, kernel_name="python3", resources={"metadata": {"path": str(ruta.parent)}}
    ).execute()
    return [o.data for c in cuaderno.cells for o in c.get("outputs", []) if "data" in o]


def exportacion_de_prueba(destino, caso):
    # La evaluación ya se ejecutó en el notebook individual. Solo se da forma a sus salidas.
    carpeta = RAIZ / "resultados/objetivos" / caso.replace(":", "__")
    inventario, mapa = caracterizar(Base())
    inventario = inventario[inventario.serie.eq(caso)].copy()
    mapa = mapa[mapa.serie.eq(caso)]
    rec = (
        inventario.groupby("motivo")
        .agg(
            series=("serie", "size"),
            **{k: (k, "sum") for k in ESTADOS},
            candidatas_pre_identidad=("candidatas_pre_identidad", "sum"),
            faltantes_elegibles=("faltantes_elegibles", "sum"),
        )
        .reset_index()
    )
    final = pd.read_csv(carpeta / "serie_final.csv")
    aplicaciones = final.loc[
        final.candidata, ["muestra", "grupo", "estado", "metodo", "configuracion", "prioridad", "motivo"]
    ].assign(serie=caso)
    por_serie, _ = cobertura(inventario, aplicaciones)
    externas = pd.read_csv(carpeta / "validacion_protocolos.csv", index_col="muestra")
    candidatas = pd.read_csv(carpeta / "predicciones_configuraciones.csv.gz", index_col="muestra")
    nombre = inventario.nombre.iloc[0]
    pares = pareadas(externas, candidatas).assign(serie=caso, nombre=nombre, trietanolamina=False)
    calidad = por_serie[
        ["serie", "nombre", "positiva", "tramo", "faltantes_elegibles", "completados"]
    ].assign(trietanolamina=False, **resumen_error(pares))
    for nombre, tabla in dict(
        caracterizacion_series=inventario,
        mapa_faltantes=mapa,
        reconciliacion=rec,
        cobertura_series=por_serie,
        aplicaciones=aplicaciones,
        calidad_series=calidad,
        predicciones_pareadas=pares,
    ).items():
        tabla.to_csv(destino / f"{nombre}.csv", index=False)


def main():
    def figuras(salidas):
        return sum("image/png" in dato for dato in salidas)

    assert {p.stem for p in (RAIZ / "notebooks").glob("*.ipynb")} == {"analisis", "analisis_global"}
    with TemporaryDirectory() as ruta:
        carpeta = Path(ruta)
        caso = "comun:pep"
        assert figuras(ejecutar("analisis", f"OBJETIVO = {caso!r}")) >= 5
        exportacion_de_prueba(carpeta, caso)
        assert figuras(ejecutar("analisis_global", f"DIRECTORIO_CSV = {ruta!r}")) >= 8
        sin_archivos = ejecutar("analisis_global", f"DIRECTORIO_CSV = {str(carpeta / 'ausente')!r}")
        assert any(
            "python -m ipre.analisis_global" in str(o.get("text/markdown", "")) for o in sin_archivos
        )
    print(
        "Cuadernos ejecutados en kernels nuevos con el caso individual, una exportación global reducida y una carpeta sin CSV."
    )


if __name__ == "__main__":
    main()
