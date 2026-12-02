"""Resultados de una sola serie: error externo, aportes pareados y efecto de completar."""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .estudio import MEDIANA, OPCIONES, POR_ID, Opcion
from .seleccion import BASE_PANEL, parear


def escribir_json(ruta, datos):
    def limpio(v):
        if isinstance(v, dict):
            return {str(k): limpio(x) for k, x in v.items()}
        if isinstance(v, (list, tuple, np.ndarray)):
            return [limpio(x) for x in v]
        if v is None or pd.isna(v):
            return None
        if isinstance(v, np.generic):
            return v.item()
        return v
    ruta.write_text(json.dumps(limpio(datos), indent=2, ensure_ascii=False, allow_nan=False)+"\n",
                    encoding="utf-8")


def metricas(t):
    a = t.dropna(subset=["pred_mM", "verdad_mM"])
    e = a.pred_mM-a.verdad_mM
    m = e.abs().groupby(a.grupo).mean()
    intervalos = a.dropna(subset=["radio90_mM"])
    error_int = (intervalos.pred_mM-intervalos.verdad_mM).abs()
    iz = np.log(a.pred_mM/a.verdad_mM) / a.get("escala_log", np.nan)
    return dict(intentos=len(t), n=len(a), grupos=a.grupo.nunique(),
                cobertura=len(a)/len(t) if len(t) else np.nan, MAE_mM=e.abs().mean(),
                RMSE_mM=np.sqrt(e.pow(2).mean()), sesgo_mM=e.mean(), MAE_grupos_mM=m.mean(),
                SD_MAE_entre_grupos_mM=m.std(), MAE_z=iz.abs().mean(),
                R2_mM=1-e.pow(2).sum()/((a.verdad_mM-a.verdad_mM.mean())**2).sum()
                if len(a) >= 3 and a.verdad_mM.nunique() > 1 else np.nan,
                n_intervalos=len(intervalos), cobertura_intervalo=(error_int <= intervalos.radio90_mM).mean(),
                amplitud_media_mM=(intervalos.pred_mM+intervalos.radio90_mM-
                                   (intervalos.pred_mM-intervalos.radio90_mM).clip(lower=0)).mean())


def comparar(valid, largo, diagnosticos, destino):
    datos = largo.reset_index()
    candidatos = {c: a.set_index("muestra") for c, a in datos.groupby("id")}
    comun = valid[["verdad_mM", "grupo", "bloque"]].join(
        datos.pivot(index="muestra", columns="id", values="pred_mM"))
    radios = datos.pivot(index="muestra", columns="id", values="radio90_mM")
    atributos = {(r.bloque, r.id): tuple(r.atributos) for r in diagnosticos.itertuples()}
    modelos = [dict(id="jerarquia", **metricas(valid))]
    fuentes, paneles = [], []

    def contraste(alt, ref, pregunta, tabla=comun):
        d = parear(tabla, alt, ref)
        ans = dict(alternativa=alt, referencia=ref, contraste=pregunta, **d)
        ans["estado"] = "comparable" if d["n_comunes"] else "sin_observaciones_comunes"
        if alt in tabla and ref in tabla and alt in radios and ref in radios:
            ids = tabla.index[tabla[alt].notna() & tabla[ref].notna()
                             & radios[alt].reindex(tabla.index).notna()
                             & radios[ref].reindex(tabla.index).notna()]
            ans["n_intervalos_comunes"] = len(ids)
            for col, clave in [(alt, "alt"), (ref, "ref")]:
                v, r, y = tabla.loc[ids, col], radios.loc[ids, col], tabla.loc[ids, "verdad_mM"]
                ans["amplitud_"+clave+"_mM"] = (v+r-(v-r).clip(lower=0)).mean()
                ans["cobertura_intervalo_"+clave] = ((v-y).abs() <= r).mean()
            den = len(tabla)
            ans["delta_cobertura"] = (d["n_alt"]-d["n_ref"])/den if den else np.nan
        return ans

    for op in OPCIONES:
        c = op.id
        tabla = candidatos.get(c, valid.iloc[:0])
        modelos.append(dict(id=c, fuente=op.fuente, panel=op.panel, metodo=op.metodo,
                            p=op.p, k=op.k, **metricas(tabla)))
        if op.fuente == "B":
            a = op.en("A").id
            d = contraste(c, a, "seleccion_de_panel_propia_de_cada_fuente")
            d["predictores_distintos_B"] = json.dumps(sorted(set().union(*(
                set(atributos.get((i, c), ())) - set(atributos.get((i, a), ())) for i in range(5)))))
            fuentes.append(d)
            fuentes.append(contraste(c, "control:"+c, "mismos_predictores_de_B_y_mismo_metodo"))
        if not op.p:
            continue
        paneles.append(contraste(c, MEDIANA.en(op.fuente).id, "metodo_frente_a_mediana"))
        if op.panel != "C1" and op.p <= 2:
            ref = Opcion(op.fuente, "C1", op.p, op.metodo, op.k).id
            paneles.append(contraste(c, ref, "familia_distinta_mismo_numero_y_metodo"))
        if op.panel in BASE_PANEL:
            ref = Opcion(op.fuente, BASE_PANEL[op.panel], op.p-1, op.metodo, op.k).id
            folds = [i for i in range(5) if len(atributos.get((i, ref), ())) == op.p-1
                     and set(atributos[(i, ref)]) < set(atributos.get((i, c), ()))]
            paneles.append(contraste(c, ref, "agregar_familia_con_predictores_base_identicos",
                                     comun[comun.bloque.isin(folds)]))
    modelos = pd.DataFrame(modelos)
    modelos.to_csv(destino/"comparacion_modelos.csv", index=False)
    pd.DataFrame(fuentes).to_csv(destino/"comparacion_fuentes.csv", index=False)
    pd.DataFrame(paneles).to_csv(destino/"comparacion_atributos.csv", index=False)
    por_grupo = []
    for campo in ["grupo", "bloque"]:
        for nombre, sub in valid.groupby(campo):
            por_grupo.append(dict(nivel=campo, condicion=nombre, **metricas(sub)))
    pd.DataFrame(por_grupo, columns=["nivel", "condicion", *metricas(valid)]).to_csv(
        destino/"estabilidad_validacion.csv", index=False)
    return modelos


def estabilidad_coeficientes(fichas):
    filas = []
    for f in fichas.to_dict("records"):
        if not isinstance(f.get("coef"), list):
            continue
        for c, coef in zip(["intercepto"]+f["atributos"], f["coef"]):
            filas.append((f["id"], f["bloque"], c, coef))
    tabla = pd.DataFrame(filas, columns=["id", "bloque", "atributo", "coef_z"])
    return tabla.groupby(["id", "atributo"]).coef_z.agg(["count", "min", "max", "std"]).reset_index()


def guardar(fig, destino, nombre):
    fig.tight_layout()
    fig.savefig(destino/(nombre+".png"), dpi=120, bbox_inches="tight")
    plt.close(fig)


def figura_original(destino, y, serie, rank):
    destino.mkdir(exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.8))
    for fuente, g in serie.groupby("cohorte"):
        obs = g.observado_mM.dropna()
        if len(obs):
            a.plot(obs.index, obs, "o", ms=4, label=fuente)
    a.set(title=y+" · mediciones", ylabel="Concentración (mM)")
    a.tick_params(axis="x", labelrotation=90, labelsize=6)
    if a.lines:
        a.legend(fontsize=7)
    r = rank[rank.admisible_exploratorio].head(7).sort_values("puntaje")
    if len(r):
        b.barh(np.arange(len(r)), r.rho, color=np.where(r.rho>0, "#18746a", "#b7683d"))
        b.set_yticks(np.arange(len(r)), [str(v)[:30] for v in r.etiqueta], fontsize=8)
    b.set(xlim=(-1.05, 1.05), xlabel="Spearman (exploratorio)", title="Predictores con mayor puntaje")
    guardar(fig, destino, "serie_y_asociaciones")


def figuras(destino, serie, valid, modelos):
    fig, axes = plt.subplots(2, 2, figsize=(9, 7))
    a, b, d, e = axes.ravel()
    v = valid.dropna(subset=["pred_mM"])
    if len(v):
        a.scatter(v.verdad_mM, v.pred_mM, color="#18746a")
        top = max(v.verdad_mM.max(), v.pred_mM.max())
        a.plot([0, top], [0, top], "k--", lw=1)
        b.bar(np.arange(len(v)), v.pred_mM-v.verdad_mM, color="#40587e")
        b.axhline(0, color="black", lw=1)
    else:
        a.text(.5,.5,"Sin predicciones externas",ha="center",transform=a.transAxes)
    a.set(xlabel="Medición oculta (mM)", ylabel="Predicción externa (mM)")
    b.set(xlabel="Consulta con respuesta", ylabel="Predicción − medición (mM)")
    for metodo, sub in modelos.dropna(subset=["MAE_mM"]).groupby("metodo"):
        d.scatter(sub.cobertura, sub.MAE_mM, s=15, alpha=.7, label=metodo)
    if d.collections:
        d.legend(fontsize=7)
    d.set(xlim=(-.03,1.03), xlabel="Fracción de mediciones con respuesta", ylabel="MAE (mM)")
    s = serie[serie.cohorte.eq("Ishii_principal")]
    for estado, color in [("experimental","#18746a"), ("estimacion_especifica","#ba5038"),
                          ("sustitucion_general","#735fa0")]:
        sub = s[s.estado.eq(estado)]
        if len(sub):
            ix = s.index.get_indexer(sub.index)
            e.scatter(ix, sub.final_mM, color=color, label=estado, s=17)
            if estado != "experimental":
                e.vlines(ix, sub.inferior_mM, sub.superior_mM, color=color, alpha=.55)
    if e.collections:
        e.legend(fontsize=7)
    e.set(xlabel="Cultivo Ishii (orden de la tabla)", ylabel="Concentración e intervalo (mM)")
    guardar(fig, destino, "validacion_e_imputacion")
    fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.2))
    for col, label in [("observado_mM","Antes"), ("final_mM","Después")]:
        v = np.sort(s[col].dropna())
        if len(v):
            a.step(v, np.arange(1,len(v)+1)/len(v), where="post", label=label)
    if a.lines:
        a.legend()
    a.set(xlabel="Concentración Ishii (mM)", ylabel="Fracción acumulada")
    b.bar(["Antes","Después"], [s.observado_mM.isna().sum(),s.final_mM.isna().sum()],
          color=["#435d7a","#18746a"])
    b.set(ylabel="Cultivos sin concentración")
    guardar(fig, destino, "antes_y_despues")


def informe(d, y, p, resumen, stats, plan, contribuciones, aviso):
    def fmt(v):
        return f"{v:.4g}" if np.isfinite(v) else "no estimable"
    n = len(p)
    imp = p.estado.isin(["estimacion_especifica", "sustitucion_general"])
    texto = [f"# {y} · informe individual", "",
             f"En {n} cultivos principales hay {p.observado_mM.count()} concentraciones originales "
             f"y {p.candidata.sum()} ausencias candidatas. Se completaron {imp.sum()}: "
             f"{p.estado.eq('estimacion_especifica').sum()} estimaciones con predictores y "
             f"{p.estado.eq('sustitucion_general').sum()} sustituciones generales.", "",
             f"La jerarquía respondió a {int(resumen['n'])} de {int(resumen['intentos'])} mediciones "
             f"ocultas. MAE: {fmt(resumen['MAE_mM'])} mM; RMSE: {fmt(resumen['RMSE_mM'])} mM; "
             f"sesgo (predicción menos medición): {fmt(resumen['sesgo_mM'])} mM. "
             f"Cobertura del intervalo entre respuestas: {fmt(resumen['cobertura_intervalo'])}.", "",
             "Orden reajustado: "+(" → ".join(r["id"] for r in plan) or "abstención")+".",
             "El rendimiento externo corresponde al procedimiento de selección completo. "
             "La regla reajustada en todos los cultivos puede ser distinta de las reglas de cada bloque.", "",
             aviso, "", "## Qué información aportó", ""]
    for titulo, conclusion in contribuciones.items():
        texto.append(f"- {titulo}: {conclusion}")
    s = stats[stats.escala.eq("mM")].set_index("etapa")
    texto.extend(["", f"La SD pasó de {fmt(s.at['pre','sd'])} a {fmt(s.at['post','sd'])} mM. "
                  f"Sin estimaciones fuera del rango observado sería {fmt(s.iloc[2].sd)} mM. "
                  "La semejanza de distribuciones no valida las estimaciones.",
                  "", "Las no detecciones no tienen una verdad experimental conocida. Una asociación "
                  "puede reflejar la condición o el método de medición; pocas perturbaciones limitan "
                  "la precisión de la evaluación. Los intervalos son empíricos, no posteriores bayesianos.",
                  "", "![Validación e imputación](figuras/validacion_e_imputacion.png)"])
    (d/"informe.md").write_text("\n".join(texto)+"\n", encoding="utf-8")
