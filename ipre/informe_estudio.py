"""Resultados de una sola serie: error externo, aportes pareados y efecto de completar."""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .comparar_final import etapas
from .estudio import MEDIANA, OPCIONES, POR_ID, Opcion
from .seleccion import BASE_PANEL, TOLERANCIA_MAE, parear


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
    intervalos = a.dropna(subset=["dentro_intervalo"])
    cubiertos = int(intervalos.dentro_intervalo.sum())
    par = a[["sigma_log", "error_abs_log"]].dropna()
    rho = par.sigma_log.corr(par.error_abs_log, method="spearman") if par.nunique().min() > 1 else np.nan
    iz = np.log(a.pred_mM/a.verdad_mM) / a.get("escala_log", np.nan)
    return dict(intentos=len(t), n=len(a), abstenciones=len(t)-len(a), grupos=a.grupo.nunique(),
                cobertura=len(a)/len(t) if len(t) else np.nan, MAE_mM=e.abs().mean(),
                RMSE_mM=np.sqrt(e.pow(2).mean()), sesgo_mM=e.mean(), MAE_grupos_mM=m.mean(),
                SD_MAE_entre_grupos_mM=m.std(), MAE_z=iz.abs().mean(),
                R2_mM=1-e.pow(2).sum()/((a.verdad_mM-a.verdad_mM.mean())**2).sum()
                if len(a) >= 3 and a.verdad_mM.nunique() > 1 else np.nan,
                n_con_sigma=int(a.sigma_z.notna().sum()), n_intervalos=len(intervalos), n_dentro=cubiertos,
                cobertura_intervalo=cubiertos/len(intervalos) if len(intervalos) else np.nan,
                amplitud_media_mM=intervalos.amplitud_mM.mean(), rho_sigma_error_log=rho)


def comparar(valid, largo, diagnosticos, destino):
    datos = largo.reset_index()
    candidatos = {c: a.set_index("muestra") for c, a in datos.groupby("id")}
    comun = valid[["verdad_mM", "grupo", "bloque"]].join(
        datos.pivot(index="muestra", columns="id", values="pred_mM"))
    atributos = {(r.bloque, r.id): tuple(r.atributos) for r in diagnosticos.itertuples()}
    modelos = [dict(id="jerarquia", **metricas(valid))]
    fuentes, paneles = [], []

    def contraste(alt, ref, pregunta, tabla=comun):
        d = parear(tabla, alt, ref)
        ans = dict(alternativa=alt, referencia=ref, contraste=pregunta, **d)
        ans["estado"] = "comparable" if d["n_comunes"] else "sin_observaciones_comunes"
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
    return modelos, pd.DataFrame(fuentes), pd.DataFrame(paneles)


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
    else:
        vacio(a, "Sin mediciones del objetivo en las fuentes")
    r = rank[rank.admisible_exploratorio].head(7).sort_values("puntaje")
    if len(r):
        b.barh(np.arange(len(r)), r.rho, color=np.where(r.rho>0, "#18746a", "#b7683d"))
        b.set_yticks(np.arange(len(r)), [str(v)[:30] for v in r.etiqueta], fontsize=8)
    else:
        vacio(b, "Sin predictores con asociación y disponibilidad suficientes")
    b.set(xlim=(-1.05, 1.05), xlabel="Spearman (exploratorio)", title="Predictores con mayor puntaje")
    guardar(fig, destino, "serie_y_asociaciones")


def comparar_protocolos(y, externas, finales, planes):
    """El error adicional tiene verdad solo en validación; los huecos reales aportan conteos."""
    wide = externas.reset_index().pivot(index="muestra", columns="protocolo", values="pred_mM")
    meta = externas[externas.protocolo.eq("original")][["grupo","bloque","verdad_mM"]]
    tabla = meta.join(wide)
    filas, contrastes = [], []
    for nombre, serie in finales.items():
        v = externas[externas.protocolo.eq(nombre)]
        s = serie[serie.cohorte.eq("Ishii_principal")]
        plan = planes[nombre]
        principal = POR_ID[plan[0]["id"]] if plan else None
        respaldo = v[v.prioridad.gt(1)]
        filas.append(dict(objetivo=y, protocolo=nombre, fuente=principal.fuente if principal else None,
                          panel=principal.panel if principal else None, metodo=principal.metodo if principal else None,
                          jerarquia=" → ".join(r["id"] for r in plan) or "abstención",
                          **metricas(v), especificas_validacion=v.tipo_respuesta.eq("estimacion_especifica").sum(),
                          generales_validacion=v.tipo_respuesta.eq("sustitucion_general").sum(),
                          n_respaldo=len(respaldo), MAE_respaldo_mM=respaldo.residuo_mM.abs().mean(),
                          observadas=s.observado_mM.count(), candidatas=int(s.candidata.sum()),
                          especificas=int(s.estado.eq("estimacion_especifica").sum()),
                          generales=int(s.estado.eq("sustitucion_general").sum()),
                          bayesianas_reales=int(s.metodo.eq("iterativo").sum()),
                          n_sigma_reales=int(s.sigma_z.notna().sum()),
                          cobertura_reales=s.loc[s.candidata, "pred_mM"].notna().mean(),
                          pendientes=int(s.final_mM.isna().sum()), SD_pre_mM=s.observado_mM.std(),
                          SD_post_mM=s.final_mM.std()))
    resumen = pd.DataFrame(filas)
    for alt, ref in [("menor_mae","original"), ("tolerancia_5","original"), ("tolerancia_5","menor_mae")]:
        d = parear(tabla, alt, ref)
        a = finales[alt].loc[lambda t: t.candidata]
        b = finales[ref].reindex(a.index)
        extra = a.pred_mM.notna() & b.pred_mM.isna()
        perdidas = a.pred_mM.isna() & b.pred_mM.notna()
        va = externas[externas.protocolo.eq(alt)]
        vb = externas[externas.protocolo.eq(ref)].reindex(va.index)
        pares = va.amplitud_mM.notna() & vb.amplitud_mM.notna()
        delta_anchos = (va.superior_mM-va.inferior_mM)-(vb.superior_mM-vb.inferior_mM)
        contrastes.append(dict(objetivo=y, alternativa=alt, referencia=ref, **d,
                               ganancia_cobertura_pp=100*(d["n_alt"]-d["n_ref"])/len(tabla) if len(tabla) else np.nan,
                               nuevas_reales=int(extra.sum()), perdidas_reales=int(perdidas.sum()),
                               delta_reales=int(extra.sum()-perdidas.sum()),
                               delta_especificas=int(a.estado.eq("estimacion_especifica").sum()-
                                                     b.estado.eq("estimacion_especifica").sum()),
                               n_intervalos_comunes=int(pares.sum()), delta_amplitud_mM=delta_anchos[pares].mean()))
    return resumen, pd.DataFrame(contrastes)


def evidencia_incremental(fuentes, paneles, plan):
    """Describe contrastes externos controlados; nunca decide un entrenamiento."""
    f = fuentes[fuentes.contraste.eq("mismos_predictores_de_B_y_mismo_metodo")].copy()
    p = paneles[paneles.contraste.eq("agregar_familia_con_predictores_base_identicos")].copy()
    panel = p.alternativa.map(lambda c: POR_ID[c].panel)
    clases = {"Gerosa MMC2": f, "Proteínas": p[panel.eq("C6")],
              "Flujos": p[panel.isin(["C7","C9a"])], "ARNm": p[panel.eq("C8")],
              "Variables fisiológicas y otras": p[panel.eq("C9b")],
              "Combinaciones de tres familias": p[panel.isin(["C9a","C9b"])]}
    usados = [POR_ID[r["id"]] for r in plan]
    clave = {"Proteínas":"proteinas","Flujos":"flujos","ARNm":"ARNm","Variables fisiológicas y otras":"otras"}
    from .estudio import FAMILIAS
    out = []
    for nombre, sub in clases.items():
        elegido = any(o.fuente == "B" if nombre == "Gerosa MMC2" else
                      o.panel.startswith("C9") if nombre.startswith("Combinaciones") else
                      clave[nombre] in FAMILIAS.get(o.panel, ()) for o in usados)
        ev = sub[(sub.n_comunes >= 10) & (sub.grupos_comunes >= 9) & (sub.bloques_comunes >= 2)]
        fav = ev[(ev.delta_grupos < -ev.SE_grupos) & (ev.bloques_mejoran > ev.bloques_comunes/2)]
        des = ev[(ev.delta_grupos > ev.SE_grupos) & (ev.bloques_empeoran > ev.bloques_comunes/2)]
        if ev.empty:
            estado, ejemplo = "insuficiente: faltan pares o grupos", sub
        elif len(fav) and len(des):
            estado, ejemplo = "mixta: depende de la configuración", ev
        elif len(fav):
            estado, ejemplo = "favorable en algunas configuraciones", fav
        elif len(des):
            estado, ejemplo = "desfavorable en algunas configuraciones", des
        else:
            estado, ejemplo = "sin ventaja ni deterioro estables", ev
        # Mostrar el contraste con más pares, no escoger el delta más llamativo.
        ej = ejemplo.sort_values(["n_comunes","grupos_comunes","alternativa"],
                                 ascending=[False,False,True]).iloc[0].to_dict()
        out.append(dict(ej, informacion=nombre, conclusion=estado, usada=elegido, evaluables=len(ev),
                        favorables=len(fav), desfavorables=len(des)))
    return pd.DataFrame(out)


def fmt(v, precision=4):
    return format(v, f".{precision}g").replace(".", ",") if pd.notna(v) and np.isfinite(v) else "no estimable"


def pct(v):
    return fmt(100*v, 3)+" %" if pd.notna(v) else "no estimable"


def aporte_texto(r):
    if not r["evaluables"]:
        return (f"Evidencia insuficiente: el contraste con más soporte tiene {r['n_comunes']} "
                f"celdas y {r['grupos_comunes']} grupos en común. No se infiere perjuicio.")
    return (f"{r['conclusion'].capitalize()}. {r['alternativa']} frente a {r['referencia']}: "
            f"ΔMAE {fmt(r['delta_MAE_mM'])} mM ({fmt(r['delta_MAE_pct'])} %), "
            f"{r['n_comunes']} celdas, mejora en {r['grupos_mejoran']}/{r['grupos_comunes']} grupos. "
            f"Δ cobertura {fmt(100*r.get('delta_cobertura',np.nan))} puntos porcentuales. "
            + ("Se usa en el reajuste." if r["usada"] else "No se usa en el reajuste."))


def informe(d, y, nombre, s, reglas, plan, ajustes, banda_final, comparacion, contrastes, evidencia, cambios, cor, aviso, info):
    actual = comparacion.set_index("protocolo").loc["tolerancia_5"]
    diferencia = contrastes[contrastes.referencia.eq("menor_mae") & contrastes.alternativa.eq("tolerancia_5")].iloc[0]
    res = reglas.set_index("id")
    ref = reglas.referencia.dropna()
    texto = [f"# {nombre} ({y}) · conclusión del estudio", "",
             f"**Datos.** {s.observado_mM.count()} mediciones y {s.observado_mM.isna().sum()} ausencias "
             f"en {len(s)} cultivos principales; {int(s.candidata.sum())} son candidatas.", "",
             "**Información experimental.** Los contrastes externos describen el aporte en las mismas celdas. "
             "La decisión final se toma solo en los grupos internos.", ""]
    for r in evidencia.to_dict("records"):
        texto.append(f"- {r['informacion']}: {aporte_texto(r)}")
    texto += ["", "**Elección interna.**"]
    if plan and len(ref):
        c = plan[0]["id"]
        r = res.loc[c]
        texto.append(f"Referencia de menor MAE: {ref.iloc[0]}. Primera opción: {c}. En sus "
                     f"{int(r.pares_ref)} mediciones comunes: MAE de referencia {fmt(r.MAE_ref_pareado_mM)} mM, "
                     f"máximo admitido {fmt(r.limite_5_mM)} mM y MAE elegido {fmt(r.MAE_alt_pareado_mM)} mM "
                     f"(cambio {fmt(r.delta_pct)} %; {r.caso_relativo}).")
        if banda_final:
            texto.append(f"Con los respaldos incluidos: MAE interno de la jerarquía "
                         f"{fmt(banda_final['MAE_alt_mM'])} frente a {fmt(banda_final['MAE_ref_mM'])} mM "
                         f"en {banda_final['n_comunes']} mediciones comunes. Fuera del soporte de la referencia "
                         f"hubo {banda_final['n_adicionales']} respuestas, con MAE "
                         f"{fmt(banda_final['MAE_adicional_mM'])} mM.")
        for i, opcion in enumerate(plan,1):
            c = opcion["id"]; op = POR_ID[c]
            cols = ajustes.fichas.get(c,{}).get("atributos",[])
            texto.append(f"- Prioridad {i}: {op.fuente}, {op.panel}, {op.metodo} " +
                         (f"(k={op.k}), " if op.k else ", ") +
                         ("predictores: "+", ".join(cols) if cols else "sustitución general sin predictores") +
                         ".")
    else:
        texto.append("Sin jerarquía reajustable. El límite del 5 % no se interpreta sin referencia comparable.")
    motivos = reglas.motivo_base[reglas.motivo_base.ne("admisible")].value_counts().head(3)
    texto.append("Principales primeros motivos de descarte: "+
                 (", ".join(f"{k} ({n})" for k,n in motivos.items()) or "ninguno")+".")
    texto += ["", "**Qué cambió por el margen.** El contraste es 5 % frente a menor MAE, con los mismos filtros. "
              f"Ganancia neta de huecos reales: {int(diferencia.delta_reales):+d} "
              f"(específicos: {int(diferencia.delta_especificas):+d}). En prueba externa hubo "
              f"{int(diferencia.n_comunes)} respuestas comunes; ΔMAE pareado "
              f"{fmt(diferencia.delta_MAE_mM)} mM ({fmt(diferencia.delta_MAE_pct)} %), "
              f"Δ cobertura {fmt(diferencia.ganancia_cobertura_pp)} puntos, "
              f"{int(diferencia.n_adicionales)} mediciones exclusivas de la alternativa "
              f"(MAE {fmt(diferencia.MAE_adicional_mM)} mM), {int(diferencia.n_perdidas)} exclusivas del control. "
              f"Δ amplitud en los {int(diferencia.n_intervalos_comunes)} intervalos comunes: "
              f"{fmt(diferencia.delta_amplitud_mM)} mM.",
              ("No se ganó cobertura real ni se sustituyeron medianas por estimaciones específicas."
               if diferencia.delta_reales <= 0 and diferencia.delta_especificas <= 0 else
               "Se ganó cobertura o información específica; su conveniencia depende del error externo y del soporte adicional."),
              "", "**Validación y aplicación.** "
              f"Se respondió a {int(actual['n'])}/{int(actual.intentos)} mediciones ocultas. "
              f"MAE {fmt(actual.MAE_mM)} mM, RMSE {fmt(actual.RMSE_mM)} mM, R² {fmt(actual.R2_mM)}, "
              f"sesgo {fmt(actual.sesgo_mM)} mM. Intervalos: cobertura {pct(actual.cobertura_intervalo)} "
              f"entre {int(actual.n_intervalos)} emitidos; amplitud media {fmt(actual.amplitud_media_mM)} mM. "
              f"Huecos reales: {int(actual.especificas)} específicos, {int(actual.generales)} medianas y "
              f"{int(actual.pendientes)} pendientes. Fracción completada de candidatas: " +
              pct((actual.especificas+actual.generales)/actual.candidatas if actual.candidatas else np.nan)+". "+aviso]
    sd = cambios[(cambios.escala == "mM") & (cambios.estadistico == "sd")].iloc[0]
    med = s.observado_mM.dropna().median()
    central = (np.isclose(s.pred_mM.dropna(), med, rtol=1e-10, atol=0).sum()
               if pd.notna(med) else 0)
    texto += ["", f"**Distribución.** SD {fmt(sd.pre)} → {fmt(sd.post)} mM ({fmt(sd.delta_pct)} %). "
              f"{central} de {s.pred_mM.count()} estimaciones coinciden con la mediana experimental. "
              "Las sustituciones centrales pueden reducir la dispersión."]
    if not cor.dropna(subset=["delta_rho"]).empty:
        r = cor.loc[cor.delta_rho.abs().idxmax()]
        texto.append(f"Mayor cambio entre los predictores examinados: {r.predictor}, "
                     f"ρ {fmt(r.rho_pre)} → {fmt(r.rho_post)} ({int(r.n_pares_pre)} → {int(r.n_pares_post)} pares).")
    texto += ["", "La cobertura del intervalo se mide ocultando positivos: no se conoce la verdad de las "
              "no detecciones. El 5 % se exige internamente; no garantiza ese límite en una perturbación nueva. "
              "Ni la similitud de distribuciones ni las correlaciones posteriores validan por sí solas las predicciones."]
    texto += ["## Incertidumbre, comparabilidad y soporte",
              f"En huecos reales, {info['aplicacion']['con_sigma']} imputaciones tienen desviación nativa. "
              f"En validación, {int(actual.n_dentro)} de {int(actual.n_intervalos)} intervalos de la jerarquía "
              f"contienen la medición. La asociación entre desviación y error absoluto en escala logarítmica "
              f"tiene ρ de Spearman {fmt(actual.rho_sigma_error_log)}."]
    if info["incertidumbre_bayes_ejemplo"]:
        ejemplo = info["incertidumbre_bayes_ejemplo"]
        texto.append(f"Entre las alternativas bayesianas, {ejemplo['id']} tiene la mayor cobertura "
                     f"(desempate por grupos, número de atributos e identificador). "
                     f"Sus límites contienen {ejemplo['n_dentro']} de {ejemplo['n_intervalos']} mediciones, "
                     f"con amplitud media {fmt(ejemplo['amplitud_media_mM'])} mM y "
                     f"ρ entre desviación y error logarítmicos de {fmt(ejemplo['rho_sigma_error_log'])}.")
    for fuente, v in info["comparabilidad"].items():
        texto.append(f"En {fuente}, Mann–Whitney dio q < 0,05 para {v['q_menor_005']} de "
                     f"{v['evaluables']} predictores evaluables. Entre los predictores de la jerarquía, "
                     f"{v['elegidos_q_menor_005']} de {v['elegidos_evaluables']} evaluables. "
                     "Un q alto admite diferencias que el tamaño muestral no permite detectar.")
    soporte = info["soporte"]
    texto.append(f"De {soporte['especificas']} estimaciones específicas, {soporte['fuera_rango']} usaron algún "
                 f"predictor fuera del rango de donantes y {soporte['fuera_q10_q90']} fuera del 80 % central. "
                 "Estos recuentos describen cada predictor por separado.")
    texto.extend(v for v in info["figuras_diagnostico"].values() if v)
    (d/"informe.md").write_text("\n\n".join(texto)+"\n",encoding="utf-8")


COLORES = {"experimental":"#16776b", "estimacion_especifica":"#cc6638",
           "sustitucion_general":"#73539c", "abstencion":"#777777"}
ETIQUETAS = {"experimental":"Medición", "estimacion_especifica":"Específica",
             "sustitucion_general":"Mediana", "abstencion":"Pendiente"}


def vacio(ax, mensaje):
    ax.text(.5,.5,mensaje,ha="center",va="center",transform=ax.transAxes,wrap=True,color="#595959")


def figura_banda(destino, reglas, plan):
    fig,(a,b)=plt.subplots(1,2,figsize=(11,4),layout="constrained")
    metodos={"ols":"#267e74","knn":"#cc6638","iterativo":"#73539c","mediana":"#45617b"}
    comparables=reglas.dropna(subset=["MAE_nucleo_mM"])
    for metodo,color in metodos.items():
        g=reglas[reglas.metodo.eq(metodo)].dropna(subset=["MAE_mM"])
        if len(g):
            a.scatter(g.cobertura, g.MAE_mM, s=18, alpha=.60, label=metodo,color=color)
        g=comparables[comparables.metodo.eq(metodo)]
        if len(g):
            b.scatter(g.cobertura,g.MAE_nucleo_mM,s=24,facecolors="none",edgecolors=color)
            ok=g[g.cumple_5.eq(True)]
            b.scatter(ok.cobertura,ok.MAE_nucleo_mM,s=29,color=color)
    if len(comparables):
        r=comparables[comparables.id.eq(comparables.referencia.iloc[0])].iloc[0]
        frontera=[]; mejor=np.inf
        for v in comparables.sort_values(["cobertura","MAE_nucleo_mM"],ascending=[False,True]).itertuples():
            if v.MAE_nucleo_mM < mejor:
                frontera.append((v.cobertura,v.MAE_nucleo_mM)); mejor=v.MAE_nucleo_mM
        b.plot(*zip(*frontera),ls=":",color="#333333",lw=1,label="Frontera de Pareto")
        b.axhline(r.limite_nucleo_5,ls="--",lw=1,color="#bb4e30",
                  label="Límite en el núcleo común")
        b.scatter(r.cobertura,r.MAE_nucleo_mM,s=110,marker="D",facecolors="none",edgecolors="black",label="Menor MAE")
        if plan:
            v=comparables[comparables.id.eq(plan[0]["id"])].iloc[0]
            b.scatter(v.cobertura,v.MAE_nucleo_mM,s=105,marker="*",color="black",label="Principal elegida")
        b.legend(fontsize=7)
        b.set_title(f"Mismas {int(r.n_nucleo)} mediciones · relleno = dentro del 5 %")
    else:
        vacio(b,"Sin referencia admisible con soporte común")
        b.set_title("Comparación para seleccionar")
    if a.collections:
        a.legend(fontsize=8)
    else:
        vacio(a,"Sin errores internos evaluables")
    a.set(title="Cada opción en sus propias respuestas",ylabel="MAE interno (mM)")
    b.set(ylabel="MAE interno en el núcleo común (mM)")
    for ax in (a,b):
        ax.set(xlabel="Cobertura de mediciones internas ocultas", xlim=(-.03,1.03))
    fig.savefig(destino/"error_y_cobertura.png",dpi=135);plt.close(fig)


def figuras(destino, serie, valid, modelos, reglas, plan, evidencia):
    figura_banda(destino,reglas,plan)
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for ax,col,titulo in zip(axes,["delta_MAE_mM","delta_MAE_pct"],["Δ MAE (mM)","Δ MAE (%)"]):
        for i,r in enumerate(evidencia.to_dict("records")):
            val=r.get(col,np.nan)
            if r["evaluables"] and np.isfinite(val):
                ax.barh(i,val,color="#27776e" if val<0 else "#bd5a38")
                ax.annotate(f" n={r['n_comunes']}",(val,i),fontsize=8,va="center")
            else:
                ax.annotate("no evaluable" if not r["evaluables"] else "base casi cero",
                            (0,i),xytext=(4,0),textcoords="offset points",fontsize=8,va="center")
        ax.axvline(0,color="#555555",lw=.7);ax.set_yticks(range(len(evidencia)),evidencia.informacion,fontsize=8)
        ax.set_ylim(-.6,len(evidencia)-.4);ax.margins(x=.3);ax.set_xlabel(titulo)
    fig.suptitle("Aporte externo en celdas comunes · negativo favorece la adición")
    guardar(fig,destino,"aporte_incremental")
    fig,axes=plt.subplots(2,2,figsize=(10,7))
    a,b,c,e=axes.ravel()
    v=valid.dropna(subset=["pred_mM"])
    if len(v):
        for tipo,g in v.groupby("tipo_respuesta"):
            a.scatter(g.verdad_mM,g.pred_mM,label=ETIQUETAS[tipo],color=COLORES[tipo],s=26)
        top=max(v.verdad_mM.max(),v.pred_mM.max());a.plot([0,top],[0,top],"k--",lw=1);a.legend(fontsize=7)
        b.axhline(0,color="black",lw=.7);b.scatter(v.pred_mM,v.residuo_mM,color="#45617b")
    else:
        vacio(a,"Sin predicciones externas");vacio(b,"No hay residuos")
    a.set(xlabel="Medición oculta (mM)",ylabel="Predicción fuera de grupo (mM)")
    b.set(xlabel="Predicción externa (mM)",ylabel="Predicción − medición (mM)")
    m=modelos[modelos.id.ne("jerarquia")].copy()
    m["clase"]=np.where(m.metodo.eq("ols"),np.where(m.p.eq(1),"OLS simple","OLS múltiple"),m.metodo)
    # Comparación descriptiva: por método mostrar la opción de más respuestas, nunca la de menor error externo.
    reps=m.sort_values(["n","grupos","p","id"],ascending=[False,False,True,True]).drop_duplicates("clase")
    for i,r in enumerate(reps.itertuples()):
        if r.n:
            c.errorbar(r.MAE_mM,i,xerr=r.SD_MAE_entre_grupos_mM if pd.notna(r.SD_MAE_entre_grupos_mM) else 0,
                       fmt="o",color="#27776e")
            e.scatter(r.cobertura,i,color="#45617b")
            if pd.notna(r.cobertura_intervalo):
                e.scatter(r.cobertura_intervalo,i,marker="x",color="#bb592f")
        else:
            for ax in (c,e):ax.annotate("sin respuesta",(0,i),fontsize=7)
    for ax in (c,e):
        ax.set_yticks(range(len(reps)), reps.clase);ax.set_ylim(-.6,len(reps)-.4)
    c.set(xlabel="MAE ± SD del MAE entre grupos (mM)")
    e.set(xlim=(-.03,1.05),xlabel="● Cobertura predictiva   × Cobertura de intervalo")
    guardar(fig,destino,"validacion_e_imputacion")
    s=serie[serie.cohorte.eq("Ishii_principal")]
    fig,axes=plt.subplots(2,3,figsize=(13,7))
    a,b,c,e,f,g=axes.ravel()
    antes=s.observado_mM.dropna().to_numpy(); despues=s.final_mM.dropna().to_numpy()
    for vals,label,color in [(antes,"Antes","#45617b"),(despues,"Después","#bd5a38")]:
        if len(vals):
            a.step(np.sort(vals),np.arange(1,len(vals)+1)/len(vals),where="post",label=label,color=color)
    if len(despues):
        a.legend(fontsize=8)
        fases = etapas(s)
        etiquetas = {"pre":"Original", "post_especificas":"+ específicas", "post_medianas":"+ medianas",
                     "post":"Final"}
        vals = [fases[k].dropna() for k in etiquetas]
        b.boxplot(vals, tick_labels=list(etiquetas.values()), showfliers=False)
        for i, v in enumerate(vals, 1):
            if len(v):
                b.errorbar(i+.12, v.mean(), yerr=v.std() if len(v)>1 else None,
                           fmt="D", ms=3, color="#316881", label="Media ± SD" if i==1 else None)
        b.tick_params(axis="x", labelrotation=25, labelsize=7)
        b.legend(fontsize=7, title="Línea central: mediana", title_fontsize=7)
        bins=np.histogram_bin_edges(despues,bins="auto")
        for vals,label,col in [(antes,"Antes","#45617b"),(despues,"Después","#bd5a38")]:
            c.hist(vals,bins=bins,histtype="step",linewidth=1.5,label=label,color=col)
        c.legend(fontsize=8)
    else:
        for ax in (a,b,c):vacio(ax,"Sin concentraciones")
    a.set(xlabel="mM",ylabel="Fracción acumulada");b.set(ylabel="Concentración (mM)");c.set(xlabel="mM",ylabel="Cultivos")
    for estado,color in COLORES.items():
        subs=s[s.estado.eq(estado)]
        if subs.empty:continue
        ix=s.index.get_indexer(subs.index)
        if estado=="abstencion":
            e.scatter(ix,np.full(len(ix),.04),transform=e.get_xaxis_transform(),marker="x",color=color,label="Pendiente (sin valor)")
        else:
            e.scatter(ix,subs.final_mM,s=14,color=color,label=ETIQUETAS[estado])
            nativas = subs.inferior_mM.notna() & subs.superior_mM.notna()
            if nativas.any():
                e.vlines(ix[nativas],subs.loc[nativas,"inferior_mM"],subs.loc[nativas,"superior_mM"],color=color,alpha=.55)
            if len(despues):
                f.hist(subs.final_mM,bins=bins,histtype="step",color=color,label=ETIQUETAS[estado])
    e.set(xlabel="Cultivo Ishii (orden de la tabla)",ylabel="Concentración (mM)");e.legend(fontsize=6)
    f.set(xlabel="Concentración (mM)",ylabel="Cultivos por procedencia")
    if len(despues):f.legend(fontsize=7)
    else:vacio(f,"Sin mediciones ni estimaciones")
    brr=g.bar(["Antes","Después"],[s.observado_mM.isna().sum(),s.final_mM.isna().sum()],color=["#45617b","#27776e"])
    g.bar_label(brr,fmt="%d",padding=3);g.set(ylabel="Cultivos sin concentración",ylim=(0,max(1,brr.datavalues.max())*1.22))
    guardar(fig,destino,"antes_y_despues")
