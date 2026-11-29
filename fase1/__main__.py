"""Desde la raíz: python -m fase1 --procesos 4. No modifica las bases SQL ni las entradas."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path

from protocolo.aplicar import aplicar, comprobar
from protocolo.datos import PRIV, SEMILLA, guardar_json, huella, leer_matriz, preparar
from protocolo.intervalos import intervalos
from protocolo.validar import particiones, validar, versiones

from . import asociaciones, baseline, comparar, informe
from .asociaciones import SALIDA
from .atributos import ESTRATEGIAS
from .modelos import ejecutar_particion


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--bloque", choices=["todos", "control", "asociacion", "seleccion", "informe"], default="todos")
    cli.add_argument("--procesos", type=int, default=4)
    args = cli.parse_args()
    if args.procesos < 1:
        cli.error("Indica al menos un proceso.")
    SALIDA.mkdir(parents=True, exist_ok=True)
    if not (PRIV/"ishii.csv").exists():
        preparar()
    if args.bloque in ("todos","control","seleccion"):
        if not (PRIV/"congelado.json").exists():
            validar(args.procesos)
        comprobar()
        ish,meta = leer_matriz("ishii"),leer_matriz("metadatos")
        div,_ = baseline.verificar_mascaras(ish,meta)
    if args.bloque in ("todos","control"):
        if not (PRIV/"auditoria_huecos.csv").exists():
            aplicar()
        if not (PRIV/"intervalos.csv.gz").exists():
            intervalos(args.procesos)
        baseline.ejecutar(args.procesos)
    if args.bloque in ("todos","asociacion"):
        asociaciones.ejecutar()
    if args.bloque in ("todos","seleccion"):
        tareas = [(n,list(tr),list(te)) for n,(tr,te) in div.items()]
        with ProcessPoolExecutor(max_workers=args.procesos) as pool:
            for n in pool.map(ejecutar_particion,tareas):
                print("Atributos y predicciones:",n,flush=True)
        comparar.ejecutar()
    if args.bloque in ("todos","seleccion","informe"):
        informe.ejecutar()
    guardar_json(SALIDA/f"ejecucion_{args.bloque}.json",dict(
        control="53cb09aba35289e265d4a8659f76d7588d4610cc", versiones=versiones(), semilla=SEMILLA,
        librerias_auxiliares={p:version(p) for p in ("matplotlib","openpyxl","threadpoolctl")},
        estrategias=list(ESTRATEGIAS), min_pares=5, permutaciones=asociaciones.PERMUTACIONES,
        ajuste_multiplicidad=["BH","BY"], min_grupos_perm=5, escalado="solo entrenamiento, concentraciones mM",
        protocolo_seleccion="por objetivo, máscara individual; >=95% del soporte del control; 10 celdas, "
                           "5 grupos, 2 victorias por bloque, mejora superior a un error estándar agrupado",
        intervalo_experimental="90% residual cruzado, máximo por perturbación; exige al menos 9 grupos",
        codigo={p.name:huella(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
        diseno_control=huella(PRIV/"diseno.json") if (PRIV/"diseno.json").is_file() else None,
        matrices={n:huella(PRIV/(n+".csv")) for n in ("ishii","mmc2","metadatos")}))
    print("Salidas:",SALIDA,flush=True)


if __name__ == "__main__":
    main()
