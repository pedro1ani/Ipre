"""Compara los mismos 30 cultivos antes y después, sin mezclar fuentes ni cohortes."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .estudio import CARPETA


def descriptivos(x):
    q1, q3 = x.quantile(.25), x.quantile(.75)
    iqr = q3-q1
    return pd.DataFrame(dict(n=x.count(), porcentaje_faltante=x.isna().mean()*100,
                             media=x.mean(), mediana=x.median(), varianza=x.var(ddof=1),
                             sd=x.std(ddof=1), iqr=iqr, asimetria=x.skew().where(x.nunique()>1),
                             minimo=x.min(), maximo=x.max(),
                             fuera_cercas_1_5_IQR=((x.lt(q1-1.5*iqr))|(x.gt(q3+1.5*iqr))).sum().where(x.count()>=4)))


def sensibilidad_extremos(pre, post, imputaciones):
    """Retira solo estimaciones marcadas en una copia temporal para medir su influencia."""
    sin_extremos = post.copy()
    marcas = imputaciones.loc[imputaciones.fuera_del_rango_Ishii.eq(True)]
    for fila in marcas.itertuples():
        if pd.notna(pre.at[fila.muestra, fila.objetivo]):
            raise ValueError("Una medición experimental no puede retirarse del análisis")
        sin_extremos.at[fila.muestra, fila.objetivo] = np.nan
    objetivos = sorted(marcas.objetivo.unique())
    tablas = []
    for etapa, datos in [("pre", pre), ("post_todas", post), ("post_sin_marcadas", sin_extremos)]:
        tabla = descriptivos(datos[objetivos])
        tabla["etapa"] = etapa
        tablas.append(tabla)
    return pd.concat(tablas).rename_axis("objetivo")


def figura_sensibilidad(dest, pre, post, sensibilidad, nombres):
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    a.boxplot([pre["comun:fum"].dropna(), post["comun:fum"].dropna()],
              tick_labels=[f"{pre['comun:fum'].count()} mediciones", "Con estimaciones"], whis=(0, 100),
              showfliers=False)
    a.set(title="Fumarato: mediana, cuartiles y rango", ylabel="Concentración (mM)")
    sd = sensibilidad.reset_index().pivot(index="objetivo", columns="etapa", values="sd")
    etapas = ["pre", "post_todas", "post_sin_marcadas"]
    colores = ["#146b68", "#b95226", "#69759c"]
    for j, (etapa, color) in enumerate(zip(etapas, colores)):
        b.barh(np.arange(len(sd)) + (j-1)*.24, sd[etapa], height=.22, color=color,
               label=["Observadas", "Con todas", "Sin las marcadas"][j])
    b.set(yticks=np.arange(len(sd)), yticklabels=nombres.loc[sd.index],
          xlabel="SD muestral (mM)", title="Sensibilidad de las señales afectadas")
    b.legend(fontsize=8)
    fig.savefig(dest/"sensibilidad.png", dpi=130)
    plt.close(fig)


def analizar(dest, original, final, registro, meta, tipo, nombres):
    ids = meta.index[meta.cohorte.eq("Ishii_principal")]
    cols = tipo.index[tipo.eq("intracellular") & ~tipo.index.str.startswith("MMC2:")]
    pre, post = original.loc[ids,cols], final.loc[ids,cols]
    log = registro[registro.muestra.isin(ids)]
    imp = log[log.estado.ne("abstencion")]
    sensibilidad = sensibilidad_extremos(pre, post, imp)
    sensibilidad.to_csv(dest/"sensibilidad.csv")
    figura_sensibilidad(dest, pre, post, sensibilidad, nombres)
    def contar(tabla):
        return tabla.objetivo.value_counts().reindex(cols, fill_value=0)
    cobertura = pd.DataFrame(dict(etiqueta=nombres[cols], observadas=pre.count(),
        faltantes_pre=pre.isna().sum(), candidatas=contar(log[log.candidata]),
        especificas=contar(imp[imp.estado.eq("estimacion_con_soporte")]),
        generales=contar(imp[imp.estado.eq("sustitucion_general")]), pendientes=post.isna().sum()))
    cobertura["imputadas"]=cobertura.especificas+cobertura.generales
    cobertura["cobertura_candidatas"]=cobertura.imputadas/cobertura.candidatas.replace(0,np.nan)
    cobertura.to_csv(dest/"cobertura.csv",index_label="objetivo")
    estad=[]
    for etapa,x in [("pre",pre),("post",post)]:
        for unidad,mat in [("mM",x),("ln_mM",np.log(x.where(x>0)))]:
            estad.append(descriptivos(mat).assign(etapa=etapa,escala=unidad))
    pd.concat(estad).to_csv(dest/"estadisticas.csv.gz",index_label="objetivo")
    # Solo estas filas pueden cambiar. Incluye también series proteicas, flujos y ARNm.
    ys = cobertura.index[cobertura.imputadas.gt(0)]
    corr = dict(objetivos=ys.to_numpy(str), series=original.columns.to_numpy(str))
    for etapa,x in [("pre",original.loc[ids]),("post",final.loc[ids])]:
        for unidad in ("nativa","ln"):
            a=x.copy()
            if unidad=="ln":
                positivas = tipo.reindex(a.columns).isin(["intracellular","extracellular","proteina","ARNm"])
                z=a.columns[positivas]
                a[z]=np.log(a[z].where(a[z]>0))
            valid=a.notna().to_numpy(np.int16)
            corr["n_"+etapa+"_"+unidad]=a[ys].notna().to_numpy(np.int16).T@valid
            corr["rho_"+etapa+"_"+unidad]=a.corr(method="spearman", min_periods=3).loc[ys].to_numpy()
    np.savez_compressed(dest/"correlaciones.npz",**corr)
    figuras(dest,pre,post,cobertura,imp,corr)
    resumen=registro.groupby(["cohorte","estado","motivo"],as_index=False).size()
    resumen.to_csv(dest/"resumen.csv",index=False)
    return resumen


def figuras(dest,pre,post,c,imp,corr):
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    ys=c.nlargest(10,"imputadas").index
    labs=c.loc[ys,"etiqueta"]
    fig,ax=plt.subplots(2,2,figsize=(14,10),layout="constrained")
    a,b,h,u=ax.ravel()
    for j,y in enumerate(ys):
        obs=pre[y].dropna()
        a.boxplot([obs,post[y].dropna()],positions=[j-.18,j+.18],widths=.28,
                  showfliers=False,manage_ticks=False)
        a.scatter(np.full(len(obs),j-.18),obs,s=8,color="#17675d",alpha=.7)
        for clase,col in [("estimacion_con_soporte","#dc7316"),("sustitucion_general","#8661a9")]:
            nuevos=imp[(imp.objetivo==y)&(imp.estado==clase)]
            a.scatter(np.full(len(nuevos),j+.18),nuevos.pred_mM,s=13,color=col)
    a.set_yscale("symlog",linthresh=.001)
    a.set(xticks=range(len(ys)),xticklabels=labs,title="Cajas pre (izq.) y post (der.); puntos por procedencia",
          ylabel="Concentración (mM; eje simétrico log)")
    a.tick_params(axis="x",labelrotation=55,labelsize=8)
    a.legend(handles=[Patch(color=k,label=v) for k,v in [("#17675d","Experimental"),
        ("#dc7316","Específica"),("#8661a9","General")]],fontsize=8)
    b.scatter(pre.std(),post.std(),s=12,color="#666666")
    k=c.index[c.imputadas.gt(0)]
    b.scatter(pre[k].std(),post[k].std(),s=23,color="#dc7316",label="Con imputaciones")
    v=max(pre.std().max(),post.std().max());b.plot([0,v],[0,v],"k--",lw=1)
    b.set(xscale="symlog",yscale="symlog",xlabel="SD antes (mM)",ylabel="SD después (mM)")
    b.legend()
    orden=np.arange(len(ys))
    h.barh(orden,c.loc[ys,"candidatas"],color="#ddd",label="Candidatas")
    h.barh(orden,c.loc[ys,"especificas"],color="#dc7316",label="Específicas")
    h.barh(orden,c.loc[ys,"generales"],left=c.loc[ys,"especificas"],color="#8661a9",label="Generales")
    h.set(yticks=orden,yticklabels=labs,xlabel="Casillas en 30 cultivos");h.legend(fontsize=8)
    u.scatter(imp.pred_mM,imp.radio90_mM,c=np.where(imp.estado.eq("sustitucion_general"),"#8661a9","#dc7316"),s=18)
    u.set(xlabel="Concentración estimada (mM)",ylabel="Radio predictivo nominal 90 % (mM)",
          xscale="log",yscale="symlog")
    fig.savefig(dest/"distribuciones_cobertura.png",dpi=150);plt.close(fig)
    todas=c.index[c.imputadas.gt(0)]
    raw=pre[todas].notna().astype(int); despues=raw.copy()
    for r in imp.itertuples():
        despues.at[r.muestra,r.objetivo]=2 if r.estado=="estimacion_con_soporte" else 3
    fig,ax=plt.subplots(2,2,figsize=(13,9),layout="constrained")
    for a,m,s in zip(ax[0],[raw,despues],["Antes","Después"]):
        a.imshow(m,aspect="auto",vmin=0,vmax=3,cmap=ListedColormap(["#eee","#17675d","#dc7316","#8661a9"]))
        a.set(title=s, xlabel="Señales con alguna imputación",ylabel="Cultivos")
    ax[0,1].legend(handles=[Patch(color=k,label=v) for k,v in [("#eee","Pendiente"),("#17675d","Experimental"),
        ("#dc7316","Específica"),("#8661a9","General")]],loc="upper center",bbox_to_anchor=(.5,-.14),ncol=4,fontsize=7)
    idx=pd.Index(corr["series"]).get_indexer(todas)
    for a,s in zip(ax[1],["pre","post"]):
        v=corr["rho_"+s+"_nativa"][:,idx]
        im=a.imshow(v,cmap="coolwarm",vmin=-1,vmax=1)
        a.set(title="Spearman "+s,xlabel="Señales modificadas",ylabel="Señales modificadas")
    fig.colorbar(im,ax=ax[1].tolist());fig.savefig(dest/"disponibilidad_correlacion.png",dpi=150);plt.close(fig)
    # Un punto por evento externo; no hay verdad experimental para los huecos reales.
    val=pd.read_csv(CARPETA/"predicciones.csv.gz").dropna(subset=["regla"])
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout="constrained")
    for j,(esc,g) in enumerate(val.groupby("escenario")):
        a,b=ax[0,j],ax[1,j]
        a.scatter(g.verdad,g.regla,s=4,alpha=.25,color="#17675d")
        v=[min(g.verdad.min(),g.regla.min()),max(g.verdad.max(),g.regla.max())]
        a.plot(v,v,"k--");a.set(xscale="log",yscale="log",title="Validación "+esc,
                                 xlabel="Conocida y ocultada (mM)",ylabel="Predicha (mM)")
        b.hist(g.regla-g.verdad,bins=80,color="#17675d");b.set(yscale="log",xlabel="Predicción − medición (mM)",ylabel="Frecuencia")
    fig.savefig(dest/"validacion_residuos.png",dpi=150);plt.close(fig)
