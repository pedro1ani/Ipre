"""Comparaciones externas: error, abstenciones y aporte sobre eventos idénticos."""
import json
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .asociaciones import cargar


def metricas(t, col):
    a=t[t[col].notna()]
    d=dict(intentos=len(t), n=len(a), cobertura=len(a)/len(t), grupos=a.grupo.nunique())
    if a.empty:return d
    for escala,y,p in [("mM",a.verdad,a[col]),("z",(np.log(a.verdad)-a.media_log)/a.escala_log,
                                              (np.log(a[col])-a.media_log)/a.escala_log)]:
        err=p-y
        d.update({f"MAE_{escala}":abs(err).mean(),f"RMSE_{escala}":np.sqrt(np.mean(err**2)),
                  f"sesgo_{escala}":err.mean()})
        # R² global agrupando metabolitos o z de distintos escaladores carece de referencia única.
        if a.objetivo.nunique()==1 and y.nunique()>1 and len(y)>=3 and (escala=="mM" or a.fold.nunique()==1):
            d["R2_"+escala]=1-(err**2).sum()/((y-y.mean())**2).sum()
    if col=="regla":
        d["cobertura_intervalo_entre_emitidos"]=(abs(a[col]-a.verdad)<=a.radio).mean()
        d["amplitud_media_mM"]=(a[col]+a.radio-(a[col]-a.radio).clip(lower=0)).mean()
    return d


def parear(t, alt, ref):
    a=t.dropna(subset=[alt,ref]).copy()
    if a.empty:return dict(n=0)
    e1=(a[alt]-a.verdad).abs();e0=(a[ref]-a.verdad).abs()
    delta=e1-e0
    dg=delta.groupby(a.grupo).mean()
    return dict(n=len(a),grupos=len(dg),MAE_alt=e1.mean(),MAE_ref=e0.mean(),
                delta_mM=delta.mean(),delta_grupos=dg.mean(),SE_delta=dg.sem(),
                bloques_mejoran=int((delta.groupby(a.fold).mean()<0).sum()),
                bloques_comunes=a.fold.nunique())


def resumir(destino,pred,coef):
    modelos=[c for c in pred if c.startswith("ols/") or c in ["mediana","knn","iterativo","regla"]]
    resultados=[]; comparaciones=[]
    for esc,t in pred.groupby("escenario"):
        for y,g in [("GLOBAL_MICRO",t),*t.groupby("objetivo")]:
            for col in modelos:
                resultados.append(dict(escenario=esc,objetivo=y,modelo=col,**metricas(g,col)))
            for alt in modelos:
                if alt=="mediana":continue
                refs=["mediana"]
                if alt.startswith("ols/"):
                    _,panel,p,politica=alt.split("/")
                    if panel in ("mixto","ampliado","prot"):refs+=["ols/met/1/"+politica,"ols/met/2/"+politica]
                for ref in refs:
                    if ref in t:comparaciones.append(dict(escenario=esc,objetivo=y,alternativa=alt,referencia=ref,**parear(g,alt,ref)))
    t=pred[pred.escenario.eq("A")].merge(pred[pred.escenario.eq("B")],on=["muestra","objetivo","verdad","grupo","fold"],suffixes=("_A","_B"),validate="one_to_one")
    assert len(t)*2==len(pred)
    for y,g in [("GLOBAL_MICRO",t),*t.groupby("objetivo")]:
        for col in modelos:
            comparaciones.append(dict(escenario="B_vs_A",objetivo=y,alternativa=col+"_B",referencia=col+"_A",
                                       **parear(g,col+"_B",col+"_A")))
    metric=pd.DataFrame(resultados)
    metric.to_csv(destino/"metricas.csv.gz",index=False)
    total=metric[metric.objetivo.eq("GLOBAL_MICRO")].copy()
    macro=metric[~metric.objetivo.eq("GLOBAL_MICRO")].groupby(["escenario","modelo"]).MAE_mM.agg(["mean","count"])
    total.join(macro.rename(columns={"mean":"MAE_macro_mM","count":"objetivos_con_pred"}),on=["escenario","modelo"]).to_csv(destino/"global.csv",index=False)
    compar=pd.DataFrame(comparaciones)
    compar.to_csv(destino/"comparaciones.csv.gz",index=False)
    # Criterio para un uso futuro; no se atribuye a esta decisión una nueva validación independiente.
    filas=[]
    for y,t in metric[metric.modelo.eq("regla") & ~metric.objetivo.eq("GLOBAL_MICRO")].groupby("objetivo"):
        apto=t[(t.grupos>=9)&(t.cobertura_intervalo_entre_emitidos>=.9)&(t.cobertura>=.5)]
        opciones=set(apto.escenario)
        dg=compar[(compar.escenario=="B_vs_A")&(compar.objetivo==y)&(compar.alternativa=="regla_B")]
        evidencia=not dg.empty and (dg.n.iloc[0]>=10 and dg.delta_grupos.iloc[0]<-dg.SE_delta.iloc[0]
                                     and dg.bloques_mejoran.iloc[0]>=3)
        esc="B" if "B" in opciones and evidencia else "A" if "A" in opciones else "abstencion"
        filas.append(dict(objetivo=y,escenario_recomendado=esc))
    # Incluye también los analitos sin una verdad Ishii positiva evaluable.
    _,tipos,etiquetas,_,_=cargar()
    ishii=tipos.index[tipos.eq("intracellular") & ~tipos.index.str.startswith("MMC2:")]
    decision=pd.DataFrame(filas).set_index("objetivo").reindex(ishii)
    decision.index.name="objetivo"
    decision["evaluado"]=decision.escenario_recomendado.notna()
    decision["escenario_recomendado"]=decision.escenario_recomendado.fillna("abstencion")
    decision["etiqueta"]=etiquetas.reindex(ishii)
    decision.to_csv(destino/"decision_por_objetivo.csv")
    grupos=[dict(escenario=e,grupo=g,modelo=c,**metricas(t,c)) for (e,g),t in pred.groupby(["escenario","grupo"])
            for c in ["mediana","regla"]]
    pd.DataFrame(grupos).to_csv(destino/"condiciones.csv",index=False)
    x,tipo,_,meta,original=cargar()
    info=[]
    for y in tipo[tipo.eq("intracellular")].index:
        if y not in original:continue
        ids=meta.index[meta.cohorte.eq("Ishii_principal")]
        obs=x.loc[ids,y].notna()
        for nombre,cols in [("metabolito",tipo.index[tipo.eq("intracellular")].difference([y])),
                            ("proteina",tipo.index[tipo.eq("proteina")])]:
            a=x.loc[ids,cols].notna()
            pares=a.loc[obs].sum()
            falta=original.loc[ids,y].isna()
            info.append(dict(objetivo=y,tipo=nombre,observados=int(obs.sum()),huecos=int(falta.sum()),
                             atributos_4_pares=int((pares>=4).sum()),atributos_7_pares=int((pares>=7).sum()),
                             huecos_con_atributo=int(a.loc[falta,pares>=4].any(axis=1).sum())))
    pd.DataFrame(info).to_csv(destino/"disponibilidad_objetivos.csv",index=False)
    atributos=[]
    for row in coef[coef.modelo.str.startswith("ols/")].itertuples():
        for a,r,n in zip(json.loads(row.atributos),json.loads(row.rho_train),json.loads(row.pares)):
            atributos.append((row.escenario,row.objetivo,row.modelo,a,row.fold,r,n))
    sel=pd.DataFrame(atributos,columns=["escenario","objetivo","modelo","atributo","fold","rho","pares"])
    if len(sel):
        est=sel.groupby(["escenario","objetivo","modelo","atributo"]).agg(bloques=("fold","nunique"),
                            rho_min=("rho","min"),rho_max=("rho","max"),pares_min=("pares","min"))
        est["frecuencia_sobre_5"]=est.bloques/5
        est["cambio_signo"]=est.rho_min*est.rho_max<0
        est.to_csv(destino/"estabilidad.csv.gz")
    # Smearing de Duan se estima en cada entrenamiento, nunca con el residual externo.
    ols=[c for c in modelos if c.startswith("ols/")]
    ext=pred.melt(id_vars=["muestra","escenario","fold","objetivo","verdad","grupo"],value_vars=ols,var_name="modelo",value_name="centro").dropna(subset=["centro"])
    ext=ext.merge(coef[["escenario","fold","objetivo","modelo","factor_media"]],on=["escenario","fold","objetivo","modelo"],validate="many_to_one")
    ext["media"]=ext.centro*ext.factor_media
    ext["residuo_mM"]=ext.centro-ext.verdad
    ext.to_csv(destino/"residuos_externos.csv.gz",index=False)
    cambios=ext.assign(sesgo_centro=ext.residuo_mM,sesgo_media=ext.media-ext.verdad).groupby(["escenario","modelo"])[["sesgo_centro","sesgo_media"]].mean()
    cambios.to_csv(destino/"inversion.csv")
    g=ext[(ext.objetivo=="comun:pep")&(ext.escenario=="A")&(ext.modelo=="ols/met/1/explorar")]
    fig,axes=plt.subplots(1,2,figsize=(9,4),layout="constrained")
    axes[0].scatter(g.verdad,g.centro);axes[1].scatter(g.centro,g.residuo_mM)
    if len(g):
        maximo=max(g.verdad.max(),g.centro.max());axes[0].plot([0,maximo],[0,maximo],"k--")
    axes[0].set(xlabel="PEP observado (mM)",ylabel="PEP predicho fuera de grupo (mM)")
    axes[1].axhline(0,color="black");axes[1].set(xlabel="Predicción (mM)",ylabel="Predicción − observación (mM)")
    fig.savefig(destino/"residuos.png",dpi=140);plt.close(fig)


def catalogo_final(destino, pred):
    """Congela un orden por objetivo sin escribir estimaciones de faltantes reales."""
    from .estudio import evaluar, seleccionar
    from threadpoolctl import threadpool_limits

    x, tipo, etiquetas, meta, original = cargar()
    principal = meta.index[meta.cohorte.eq("Ishii_principal")]
    gerosa = meta.index[meta.dataset_id.eq("MMC2")]
    decision = pd.read_csv(destino/"decision_por_objetivo.csv").set_index("objetivo")
    tipos = tipo.map(lambda v: "met" if v in ("intracellular","extracellular") else
                     "prot" if v=="proteina" else "flujo" if v.startswith("flujo") else "otro")
    from .matriz import RAIZ
    etiquetas = etiquetas.astype(str).str.lower()
    for p in pd.read_csv(RAIZ/"auditoria/homologacion_maestra.csv").query("fila_elegida_ishii==True").itertuples():
        etiquetas["comun:"+p.metabolito]=p.original_label.lower()
    partes=[]
    with threadpool_limits(limits=1):
        for esc,train in [("A",principal),("B",principal.append(gerosa))]:
            ys=decision.index[decision.escenario_recomendado.eq(esc)]
            if not len(ys):continue
            t=pred[pred.escenario.eq(esc)&pred.objetivo.isin(ys)].rename(columns={"fold":"interno"})
            reglas=seleccionar(t)
            # Consulta de entrenamiento solo para construir fichas; se descartan sus predicciones.
            _,fichas=evaluar(x,tipos,etiquetas.to_numpy(),train,principal[:1],principal,
                             x.columns.get_indexer(ys),True)
            f=reglas.merge(fichas,on=["objetivo","modelo"],validate="one_to_one")
            iqr=original.loc[principal,ys].quantile(.75)-original.loc[principal,ys].quantile(.25)
            f=f[(f.radio<=2*f.objetivo.map(iqr))&f.objetivo.map(iqr).gt(0)].copy()
            f["escenario"]=esc
            partes.append(f)
    fin=pd.concat(partes,ignore_index=True) if partes else pd.DataFrame(columns=["objetivo","modelo","ganancia"])
    fin=fin.assign(control=fin.modelo.eq("mediana")).sort_values(
        ["objetivo","control","ganancia","modelo"],ascending=[True,True,False,True])
    fin["orden"]=fin.groupby("objetivo").cumcount()+1
    fin.to_csv(destino/"catalogo_final.csv.gz",index=False)
    decision["opciones_ajustadas"]=decision.index.map(fin.objetivo.value_counts()).fillna(0).astype(int)
    decision["escenario_validacion"]=decision.escenario_recomendado
    decision.loc[decision.opciones_ajustadas.eq(0),"escenario_recomendado"]="abstencion"
    decision.to_csv(destino/"decision_por_objetivo.csv")
