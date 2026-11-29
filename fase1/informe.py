"""Tablas de lectura: las mismas consultas por objetivo y la misma perturbación por remuestreo."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from protocolo.datos import PUB, leer_matriz
from protocolo.validar import particiones
from .asociaciones import SALIDA
from .atributos import relaciones, seleccionar

CLAVES = ["fold", "evento", "objetivo"]


def por_objetivo(p):
    """Parear antes de calcular errores; diferencia siempre candidato menos control."""
    filas = []
    for (vista, tipo), datos in p.groupby(["vista", "tipo"]):
        for (metodo, estrategia), candidato in datos.groupby(["metodo", "estrategia"]):
            if estrategia not in {"Anidada", "S0", "S1", "S2", "S3", "S4", "S5", "S6",
                                  "Estable", "No_redundante"}:
                continue
            refs = {"S0": (metodo if metodo != "KNN" else "KNN3", "S0"),
                    "Ponderada": (metodo if metodo != "KNN" else "KNN3", "Ponderada")}
            if metodo == "KNN" and estrategia == "Anidada":
                refs["KNN5_ponderada"] = ("KNN5", "Ponderada")
            for etiqueta, (m, s) in refs.items():
                if (metodo, estrategia) == (m, s):
                    continue
                ctrl = datos[(datos.metodo == m) & (datos.estrategia == s)]
                if ctrl.empty:
                    continue
                par = candidato.merge(ctrl[CLAVES + ["pred"]], on=CLAVES, validate="one_to_one",
                                      suffixes=("", "_control"))
                assert len(par) == len(candidato) == len(ctrl)
                ok = par.pred.notna() & par.pred_control.notna()
                par["error"] = (par.pred - par.verdad).abs().where(ok)
                par["error_control"] = (par.pred_control - par.verdad).abs().where(ok)
                par["sesgo"] = (par.pred - par.verdad).where(ok)
                par["grupos_par"] = par.grupo.where(ok)
                par["solo_candidato"] = par.pred.notna() & par.pred_control.isna()
                par["solo_control"] = par.pred.isna() & par.pred_control.notna()
                z = par.groupby("objetivo").agg(intentos=("evento","size"), comunes=("error","count"),
                    grupos_comunes=("grupos_par","nunique"), MAE_mM=("error","mean"),
                    MAE_control_mM=("error_control","mean"), sesgo_mM=("sesgo","mean"),
                    solo_candidato=("solo_candidato","sum"), solo_control=("solo_control","sum")).reset_index()
                z["delta_MAE_mM"] = z.MAE_mM - z.MAE_control_mM
                filas.append(z.assign(vista=vista, tipo=tipo, metodo=metodo, estrategia=estrategia,
                                      referencia=etiqueta))
    return pd.concat(filas, ignore_index=True)


def grafico_delta(destino, delta):
    tabla = delta[(delta.tipo == "individual") & (delta.estrategia == "Anidada") &
                  (delta.referencia == "Ponderada_canonica")]
    metodos = ["KNN", "Iterativo", "BayesianRidge"]
    fig, ax = plt.subplots(figsize=(7.0, 3.6), constrained_layout=True)
    for vista, offset, color in [("perturbacion", -.12, "#00736d"), ("serie", .12, "#a65327")]:
        t = tabla[tabla.vista.eq(vista)].set_index("metodo").loc[metodos]
        d = t.delta_MAE_mM
        ax.errorbar(d, np.arange(3)+offset, xerr=[d-t.IC95_delta_inf, t.IC95_delta_sup-d],
                    fmt="o", capsize=3, color=color, label="Por perturbación" if offset < 0 else "Por serie")
    ax.axvline(0, color="#555555", ls="--", lw=1)
    ax.set(yticks=range(3), yticklabels=["KNN", "Iterativo", "Bayesian Ridge directa"],
           xlabel="Cambio en MAE (mM) frente al panel ponderado",
           title="¿Mejora elegir el panel dentro del entrenamiento?")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=.18)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(destino / "error_pareado.png", dpi=170)
    plt.close(fig)


def ejecutar():
    dest = SALIDA
    inventario = pd.read_csv(PUB / "inventario.csv")
    inventario[inventario.decision.eq("candidato_preliminar")].to_csv(dest/"diccionario_metabolitos.csv", index=False)
    campos = CLAVES + ["grupo", "vista", "tipo", "estrategia", "metodo", "pred", "verdad", "sd_Bayes_mM"]
    p = pd.read_csv(dest / "predicciones_seleccion.csv.gz", usecols=campos)
    directa = p[p.metodo.eq("BayesianRidge")].copy()
    directa.groupby(["vista","tipo","estrategia"]).sd_Bayes_mM.agg(
        con_desviacion="count", mediana_condicional_mM="median", media_condicional_mM="mean"
    ).to_csv(dest/"incertidumbre_bayesiana.csv")
    por_objetivo(p).to_csv(dest / "comparacion_pareada_por_objetivo.csv.gz", index=False,
                           compression={"method":"gzip","mtime":0})
    f = pd.read_csv(dest / "feature_selection_stability.csv")
    base = f.drop_duplicates(["objetivo", "estrategia"])
    estabilidad = base.groupby("estrategia").Jaccard_medio_panel.agg(["count","median","mean"])
    estabilidad.to_csv(dest / "estabilidad_por_estrategia.csv")
    r = pd.read_csv(dest / "estrategia_interna_por_objetivo.csv")
    r[r.particion.eq("F")].groupby(["familia","metodo","estrategia","razon"]).size().rename(
        "objetivos").to_csv(dest / "decisiones_30_cultivos.csv")
    ish, meta = leer_matriz("ishii"), leer_matriz("metadatos")
    rel = relaciones(ish, meta.grupo)
    finales = []
    for f in r[r.particion.eq("F")].itertuples():
        atributos = seleccionar(rel, f.objetivo)[f.estrategia]
        finales.append(dict(objetivo=f.objetivo, familia=f.familia, metodo=f.metodo, estrategia=f.estrategia,
                            razon=f.razon, elegible=f.objetivo in rel.elegibles,
                            n_atributos=len(atributos), atributos="|".join(atributos)))
    pd.DataFrame(finales).to_csv(dest/"protocolo_por_objetivo.csv", index=False)
    # Bayesian Ridge directa descarta además las columnas constantes en las filas con y observado.
    # Se registra el panel efectivo, incluso cuando S0 admite un candidato sin pares.
    planes = pd.read_csv(dest/"spearman_feature_selection.csv",keep_default_na=False)
    divisiones, _ = particiones(ish, meta)
    for fold, idx in planes.groupby("fold").groups.items():
        train = ish.loc[divisiones[fold][0]]
        for y, iy in planes.loc[idx].groupby("objetivo").groups.items():
            varian = set(train.columns[train.loc[train[y].notna()].nunique().ge(2)])
            planes.loc[iy, "atributos_BayesianRidge"] = planes.loc[iy,"atributos"].map(
                lambda s: "|".join(c for c in s.split("|") if c in varian))
    planes.to_csv(dest/"spearman_feature_selection.csv",index=False)
    grafico_delta(dest, pd.read_csv(dest / "baseline_vs_spearman.csv"))


if __name__ == "__main__":
    ejecutar()
