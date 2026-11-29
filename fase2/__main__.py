"""Ejecutar desde la raíz: python -m fase2 [--modelo ruta/iML1515.json]."""
import argparse

from threadpoolctl import threadpool_limits

from .datos import preparar_datos
from .factibilidad import comparar_ausencias, factibilidad
from .informe import documentar, empaquetar, figuras, globales
from .paneles import validar_paneles
from .red import mapear
from .regresion import analizar
from .validacion import evaluar_pares, resumir_pares


def ejecutar(modelo=None):
    with threadpool_limits(limits=1):
        met, prot, meta, identidad = preparar_datos()
        print("Bloque 4: matriz y trazabilidad verificadas.", flush=True)
        red = mapear(prot, identidad, modelo)
        analizar(met, prot, meta)
        externas = evaluar_pares(met, prot, meta)
        metricas = resumir_pares(met, prot, meta, externas)
        validar_paneles(met, prot, meta)
        print("Bloque 5: rectas, paneles y controles externos evaluados.", flush=True)
        comparaciones = comparar_ausencias(met, prot, meta)
        casos, _ = factibilidad(met, prot, meta, comparaciones, metricas, red)
        figuras(met, prot)
        globales()
        documentar(met, prot, meta)
        print(casos.categoria.value_counts().to_string(), flush=True)
        print("Resultados:", empaquetar(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modelo", type=str, help="JSON local de la versión fijada de iML1515.")
    ejecutar(parser.parse_args().modelo)
