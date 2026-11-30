"""Desde la raíz: python -m fase3 [estudiar|imputar|todo]."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd
from threadpoolctl import threadpool_limits

from auditoria.verificar import verificar
from protocolo.datos import preparar
from protocolo.validar import particiones
from .aporte import aprender_aportes
from .comparaciones import aporte_por_objetivo
from .controles_panel import controles_panel
from .trazabilidad import piloto, verificar_particiones
from .aplicacion import congelar, imputar
from .controles import aporte_distancia, control_original, sensibilidad_proteinas
from .diseno import entradas, guardar
from .experimentos import particion
from .informe import atributos, empaquetar, figuras, nuevos_objetivos, resumir_reglas
from .metricas import contrastes, externas, metricas
from .regla import aprender


def cerrar_estudio(m, p, meta, splits, folds, reglas, aportes, control, procesos):
    verificar_particiones()
    resumir_reglas(reglas)
    orig = control_original(control, splits, procesos)
    t = externas(reglas, folds, orig, aportes)
    piloto(t)
    azar, mismas = controles_panel(folds, procesos)
    aporte_por_objetivo(t, azar, mismas)
    metricas(t)
    contrastes(t)
    nuevos_objetivos(t)
    atributos(splits)
    aporte_distancia(m, p, meta, folds)
    sensibilidad_proteinas(m, p, meta, folds)
    congelar()
    print("Estudio congelado; la evaluación no completa huecos reales.", flush=True)


def estudiar(procesos, control):
    verificar()
    preparar()
    m, p, meta = entradas()
    splits, folds = particiones(m, meta)
    with ProcessPoolExecutor(procesos) as pool:
        for k, n in pool.map(particion, [(k, a, b, False) for k, (a, b) in splits.items()]):
            print(f"{k}: {n} máscaras", flush=True)
        reglas = pd.concat(pool.map(aprender, [*folds, "F"]), ignore_index=True)
        aportes = pd.concat(pool.map(aprender_aportes, [*folds, "F"]), ignore_index=True)
    guardar(aportes, "reglas_aporte_internas.csv.gz")
    guardar(reglas, "final_model_rules_internas.csv.gz")
    cerrar_estudio(m, p, meta, splits, folds, reglas, aportes, control, procesos)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("etapa", choices=["estudiar", "imputar", "todo"], nargs="?", default="todo")
    parser.add_argument("--procesos", type=int, default=4)
    parser.add_argument("--control", type=Path,
                        help="Directorio del protocolo original ya validado; se coteja antes de usarlo.")
    args = parser.parse_args()
    if args.procesos < 1:
        parser.error("--procesos debe ser positivo")
    with threadpool_limits(limits=1):
        if args.etapa in ("estudiar", "todo"):
            estudiar(args.procesos, args.control)
        if args.etapa in ("imputar", "todo"):
            real = imputar(args.procesos)
            figuras(real)
            print(real.estado.value_counts().to_string(), flush=True)
            print("Resultados:", empaquetar(), flush=True)


if __name__ == "__main__":
    main()
