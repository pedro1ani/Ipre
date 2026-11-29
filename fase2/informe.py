"""Resumen de comparaciones pareadas y guía de lectura del paquete."""
from importlib.metadata import version
from pathlib import Path
import hashlib
import json
import platform
import zipfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from protocolo.datos import RAIZ, SEMILLA, huella
from protocolo.validar import particiones
from .datos import MIN_GRUPOS, MIN_PARES, SALIDA, SQL, SQL_MM, guardar
from .red import REVISION, SHA256, URL


def globales():
    t = pd.read_csv(SALIDA/"paneles_predicciones.csv.gz")
    resumen = []
    for serie, z in t.groupby(t.fold.str[0]):
        for metodo, control in [("seleccion_anidada", "mediana"), ("Ridge_3met_1prot", "Ridge_3met")]:
            a = z.dropna(subset=[metodo, control]).copy()
            a["error"] = (a[metodo]-a.verdad_mM).abs()
            a["referencia"] = (a[control]-a.verdad_mM).abs()
            a["delta"] = a.error-a.referencia
            por_grupo = a.groupby("grupo").delta.agg(["sum", "size"])
            rng = np.random.default_rng(SEMILLA)
            sorteos = rng.integers(len(por_grupo), size=(5000, len(por_grupo)))
            delta = por_grupo["sum"].to_numpy()[sorteos].sum(
                axis=1)/por_grupo["size"].to_numpy()[sorteos].sum(axis=1)
            li, ls = np.quantile(delta, [.025, .975])
            resumen.append(dict(validacion=serie, metodo=metodo, control=control, intentos=len(z), n_comunes=len(a),
                                n_grupos=a.grupo.nunique(), n_objetivos=a.objetivo.nunique(), MAE_micro=a.error.mean(),
                                MAE_control_micro=a.referencia.mean(), delta_micro_mM=a.delta.mean(),
                                delta_macro_mM=a.groupby("objetivo").delta.mean().mean(), delta_micro_IC95_inf=li, delta_micro_IC95_sup=ls))
    res = pd.DataFrame(resumen)
    guardar(res, "paneles_comparacion_global.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), constrained_layout=True, sharey=True)
    for ax, (nombre, etiqueta) in zip(axes, [("seleccion_anidada", "Panel de proteínas frente a mediana"),
                                             ("Ridge_3met_1prot", "Añadir una proteína a tres metabolitos")]):
        v = res[res.metodo.eq(nombre)].set_index("validacion").loc[["E", "S"]]
        for i, row in enumerate(v.itertuples()):
            ax.plot([row.delta_micro_IC95_inf, row.delta_micro_IC95_sup], [i, i], color="#126565", lw=3)
            ax.scatter(row.delta_micro_mM, i, color="#123b44", zorder=3)
        ax.axvline(0, color="#777", linestyle="--")
        ax.set(yticks=[0, 1], yticklabels=["Perturbación", "Serie"],
               xlabel="Cambio de MAE (mM)", title=etiqueta)
        if not ax.yaxis_inverted():
            ax.invert_yaxis()
        ax.grid(axis="x", alpha=.2)
    fig.suptitle("Mismas mediciones · valores negativos indican menor error")
    fig.savefig(SALIDA/"efecto_global.png", dpi=160)
    plt.close(fig)
    return res


def figuras(met, prot):
    t = pd.read_csv(SALIDA/"protein_metabolite_regressions.csv").set_index(["objetivo", "proteina"])
    panel = [("pep", "eno"), ("s7p", "talB"), ("fum", "fumA"), ("succ", "sucC")]
    fig, axes = plt.subplots(3, 4, figsize=(13, 8), constrained_layout=True)
    for j, (y, g) in enumerate(panel):
        z = pd.concat([met[y], prot[g]], axis=1).dropna()
        r = t.loc[(y, g)]
        axes[0, j].scatter(z[g], z[y], s=19, color="#177d78")
        if np.isfinite(r.pendiente) and len(z):
            xx = np.array([z[g].min(), z[g].max()])
            axes[0, j].plot(xx, r.intercepto+xx*r.pendiente, color="#274760")
            axes[1, j].scatter(z[g], z[y]-r.intercepto-z[g]*r.pendiente, s=19, color="#177d78")
        axes[1, j].axhline(0, color="#777", lw=1)
        for obs, estilo, color in [(True, "y medido", "#177d78"), (False, "y ausente", "#b44b32")]:
            v = prot.loc[met[y].notna().eq(obs), g].dropna().sort_values().to_numpy()
            if len(v):
                axes[2, j].ecdf(v, label=f"{estilo} (n={len(v)})", color=color)
        axes[0, j].set_title(f"{g} → {y} · {len(z)} pares")
        axes[2, j].set_xlabel(f"{g} (mg/g peso seco)")
        axes[2, j].legend(fontsize=7, loc="best")
    for ax, titulo in zip(axes[:, 0], ["Metabolito (mM)", "Residuo (mM)", "Fracción acumulada"]):
        ax.set_ylabel(titulo)
    fig.suptitle("Cuatro parejas especificadas de antemano · recta descriptiva y datos originales de Ishii")
    fig.savefig(SALIDA/"relaciones_y_dominio.png", dpi=160)
    plt.close(fig)


def documentar(met, prot, meta):
    splits, _ = particiones(met, meta)
    datos = [SQL, SQL_MM, *(RAIZ/"sources"/x for x in ("ishii.xlsx", "mmc2.xlsx", "mmc3.xlsx", "mmc4.xlsx",
                                                       "Ishii_methods.pdf", "Gerosa_methods.pdf")), RAIZ/"auditoria/homologacion_maestra.csv",
             SALIDA/"multiomics_matrix.csv", SALIDA/"mascaras_individuales.csv.gz"]
    manifest = dict(versiones={"python": platform.python_version(), **{s: version(s) for s in
                                                                       ["numpy", "pandas", "scipy", "scikit-learn", "openpyxl", "matplotlib", "threadpoolctl"]}},
                    semilla=SEMILLA, min_pares=MIN_PARES, min_grupos=MIN_GRUPOS,
                    modelo_red={"modelo": "iML1515", "revision": REVISION, "url": URL, "sha256": SHA256},
                    fuentes={str(p.relative_to(RAIZ)) if p.is_relative_to(
                        RAIZ) else p.name: huella(p) for p in datos},
                    grupos=meta.grupo.to_dict(), series=meta.serie_familia.to_dict(), metabolitos=list(met), proteinas=list(prot),
                    particiones={k: {"entrenamiento": list(a), "prueba": list(b)}
                                 for k, (a, b) in splits.items()},
                    criterio_prediccion="mM; negativos o predictores ausentes: abstencion; sin imputar proteinas",
                    comparaciones="MAE pareado; bootstrap de grupos sobre predicciones externas congeladas, 5000 sorteos",
                    codigo={str(p.relative_to(RAIZ)): huella(p) for folder in ["fase2", "protocolo", "fase1", "auditoria"]
                            for p in sorted((RAIZ/folder).glob("*.py"))})
    (SALIDA/"configuracion.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    leer = (RAIZ/"fase2/README.md").read_text(encoding="utf-8")
    (SALIDA/"LEER_PRIMERO.md").write_text(leer, encoding="utf-8")


def empaquetar():
    salida = SALIDA.parent/"IPre_Fase_II_resultados.zip"
    nombres = """LEER_PRIMERO.md configuracion.json protein_inventory.csv protein_gene_mapping.csv
    multiomics_sample_mapping.csv multiomics_matrix.csv multiomics_missingness.csv
    biological_protein_metabolite_mapping.csv protein_metabolite_regressions.csv protein_metabolite_spearman.csv
    protein_predictor_ranking.csv regression_validation.csv mann_whitney_results.csv distribution_effect_sizes.csv
    extrapolation_analysis.csv imputation_feasibility.csv protein_run_trace.csv.gz metabolite_trace.csv.gz
    comparabilidad_estudios.csv disponibilidad.png identidad_metabolitos_red.csv predicciones_externas.npz
    mascaras_individuales.csv.gz entrenabilidad_por_bloque.csv.gz atributos_por_particion.csv.gz seleccion_anidada.csv
    paneles_predicciones.csv.gz paneles_validacion.csv paneles_comparacion_global.csv efecto_global.png
    relaciones_y_dominio.png""".split()
    archivos = sorted(SALIDA/n for n in nombres)
    entradas = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}" for p in archivos]
    marca = SALIDA/"SHA256SUMS.txt"
    marca.write_text("\n".join(entradas)+"\n", encoding="utf-8")
    with zipfile.ZipFile(salida, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in [*archivos, marca]:
            z.write(p, arcname=p.name)
    return salida
