"""Figuras individuales de comparabilidad, incertidumbre nativa y soporte físico."""
import json

import matplotlib.pyplot as plt
import numpy as np

from .comparabilidad import grupos_comparacion
from .informe_estudio import fmt, guardar


def figura_comparabilidad(destino, base, y, muestras, mw, rank):
    ev = mw[mw.contraste.eq("Ishii") & mw.estado.eq("evaluable")].copy()
    if ev.empty:
        return False, "Ningún predictor tiene variación y dos perturbaciones independientes en cada grupo Ishii."
    ev["puntaje"] = ev.predictor.map(rank.puntaje)
    filas = ev.sort_values(["en_jerarquia", "puntaje", "predictor"], ascending=[False, False, True]).head(3)
    _, ids_a, ids_b = next(grupos_comparacion(base, y, muestras))
    fig, axes = plt.subplots(1, len(filas), figsize=(3.9*len(filas), 4.2), squeeze=False)
    for ax, r in zip(axes.flat, filas.itertuples()):
        for pos, ids, color in [(1, ids_a, "#24776b"), (2, ids_b, "#b85a32")]:
            x = base.fisica.loc[ids, r.predictor].where(base.x.loc[ids, r.predictor].notna()).dropna()
            grupos = base.meta.grupo.reindex(x.index)
            x = x[~grupos.isin(r.grupos_mixtos.split("|"))]
            medianas = x.groupby(grupos).median().to_numpy()
            ax.boxplot([medianas], positions=[pos], widths=.45, showfliers=False)
            ax.scatter(pos + np.linspace(-.12,.12,len(x)), x, s=16, color=color, alpha=.7)
        ax.set_xticks([1, 2], [f"Donantes\n{r.n_grupos_A} grupos", f"Candidatos\n{r.n_grupos_B} grupos"])
        ax.set_title(f"{base.series.at[r.predictor, 'etiqueta']}\nU={fmt(r.U)}   p={fmt(r.p, 2)}   r={fmt(r.r_biserial, 2)}", fontsize=9)
        ax.set_ylabel(f"{r.predictor} ({r.unidad})", fontsize=8)
    fig.suptitle("Ishii · puntos por cultivo y cajas de medianas por perturbación")
    guardar(fig, destino, "comparabilidad_predictores")
    return True, ""


def figura_individual(destino, serie):
    pred = serie.dropna(subset=["pred_mM"])
    if pred.empty:
        return False, "La jerarquía se abstuvo en todos los huecos o la serie carece de huecos elegibles."
    fig, ax = plt.subplots(figsize=(max(6, .35*len(pred)), 3.8))
    posiciones = np.arange(len(pred))
    for metodo, grupo in pred.groupby("metodo"):
        ix = pred.index.get_indexer(grupo.index)
        ax.scatter(ix, grupo.pred_mM, label=metodo, zorder=3)
    bayes = pred.dropna(subset=["inferior_mM", "superior_mM"])
    if len(bayes):
        ax.vlines(pred.index.get_indexer(bayes.index), bayes.inferior_mM, bayes.superior_mM,
                  color="#66418c", lw=2, label="Intervalo predictivo nativo 90 %")
    mensaje = "" if len(bayes) else "Ninguna imputación real de esta jerarquía utilizó un intervalo bayesiano."
    ax.set_title(mensaje or "Concentración imputada e intervalo predictivo por cultivo", fontsize=10)
    ax.set_xticks(posiciones, pred.index, rotation=65, ha="right")
    ax.set_ylabel("Concentración (mM)")
    ax.legend(fontsize=8)
    guardar(fig, destino, "incertidumbre_individual")
    return True, mensaje


def figura_error(destino, valid, largo, ejemplo):
    grupos = [("Jerarquía del 5 %", valid)]
    if ejemplo:
        grupos.append((ejemplo["id"], largo[largo.id.eq(ejemplo["id"])]))
    grupos = [(nombre, g.dropna(subset=["sigma_log","error_abs_log"])) for nombre, g in grupos]
    grupos = [(nombre, g) for nombre, g in grupos if len(g)]
    if not grupos:
        return False, "Ninguna configuración bayesiana pudo predecir una medición externa oculta."
    fig, axes = plt.subplots(1, len(grupos), figsize=(4.7*len(grupos),3.6), squeeze=False)
    for ax, (nombre, g) in zip(axes.flat, grupos):
        ax.scatter(g.sigma_log, g.error_abs_log, alpha=.7, color="#66418c")
        ax.set(xlabel="Desviación predictiva (ln mM)", ylabel="Error absoluto en ln(mM)",
               title=f"{nombre} · {len(g)} mediciones externas")
    guardar(fig, destino, "incertidumbre_y_error")
    if len(grupos) == 1 and grupos[0][0] != "Jerarquía del 5 %":
        return True, "La jerarquía no emitió intervalos externos. Se muestra una alternativa bayesiana evaluada."
    return True, ""


def figura_soporte(destino, base, serie):
    datos = {}
    for muestra, fila in serie.dropna(subset=["pred_mM"]).iterrows():
        for predictor, v in json.loads(fila.soporte_predictores).items():
            if v.get("valor") is not None and v["n_donantes"]:
                datos.setdefault(predictor, []).append((muestra, v))
    if not datos:
        return False, "No hubo estimaciones específicas con predictores medidos que situar frente a sus donantes."
    fig, axes = plt.subplots(len(datos), 1, figsize=(8, sum(2+.24*len(v) for v in datos.values())), squeeze=False)
    for ax, (c, valores) in zip(axes.flat, datos.items()):
        for i, (_, v) in enumerate(valores):
            ax.hlines(i, v["minimo"], v["maximo"], color="#8da7a3", lw=1,
                      label="Rango de donantes" if not i else None)
            ax.hlines(i, v["q10"], v["q90"], color="#22796d", lw=5,
                      label="Percentiles 10–90" if not i else None)
            ax.scatter(v["valor"], i, color="#ba4d29", s=28, zorder=3, label="Cultivo" if not i else None)
        ax.set_yticks(range(len(valores)), [f"{m} (n={v['n_donantes']})" for m,v in valores], fontsize=8)
        ax.set(xlabel=f"{c} ({base.series.at[c, 'unidad_comparable']})", title=str(base.series.at[c, "etiqueta"]))
    axes.flat[0].legend(fontsize=8, bbox_to_anchor=(1,1), loc="upper left")
    guardar(fig, destino, "soporte_experimental")
    return True, ""
