"""Validación anidada por perturbación: python -m ipre.estudio."""
import json
import math
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student
from sklearn.exceptions import ConvergenceWarning
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits

from .asociaciones import cargar, estandarizar, mapa, rho_y_pares
from .matriz import RAIZ
from .referencias import referencias
from .regresiones import ajustar

CARPETA = RAIZ/"resultados"/"estudio"
PANELES = {"met": ("met",), "prot": ("prot",), "flujo": ("flujo",),
           "mixto": ("met","prot"), "ampliado": ("met","prot","otro")}
# Dos políticas de cribado se comparan internamente; no son pruebas de significancia.
POLITICAS = {"explorar": (4, 0.), "exigir": (7, .5)}


def particiones(ids, grupos, n):
    for a,b in GroupKFold(n_splits=n).split(ids, groups=grupos.loc[ids]):
        train, test = ids[a], ids[b]
        assert set(grupos.loc[train]).isdisjoint(grupos.loc[test])
        yield train, test


def candidatos(r, n, disponibilidad, y, tipos, etiquetas, minimo, umbral):
    admitido = (n[y]>=minimo) & np.isfinite(r[y]) & (abs(r[y])>=umbral)
    admitido &= (etiquetas != etiquetas[y])
    admitido[y] = False
    # La penalización de soporte evita premiar un rho extremo basado en muy pocos pares.
    score = abs(r[y])*np.sqrt(n[y])*disponibilidad
    orden = np.argsort(-score,kind="stable")
    return {k:[int(i) for i in orden if admitido[i] and tipos[i]==k and disponibilidad[i]>0]
            for k in ("met","prot","flujo","otro")}


def elegir(lista, y, r, n, bloques, minimo, numero):
    if len(bloques)>numero:
        return []
    elegidos=[]
    for k in range(numero):
        opciones = lista[bloques[k % len(bloques)]]
        for i in opciones:
            if i not in elegidos and all(n[i,j]>=minimo and np.isfinite(r[i,j])
                                         and abs(r[i,j])<.90 for j in elegidos):
                elegidos.append(i); break
        else:
            return []
    return elegidos


def evaluar(x,tipo,etiqueta,train,test,base,objetivos,diagnostico=False):
    # Ningún predictor se construye con otras mediciones ocultas: máscara individual por objetivo.
    z,mu,sd=estandarizar(x,train)
    Z=z.loc[train].to_numpy(); Q=z.loc[test].to_numpy()
    rho,n=rho_y_pares(z.loc[train])
    r=rho.to_numpy(); nm=np.array(x.columns); tipos=tipo.to_numpy()
    ish=train.isin(base)
    paquetes=[]; fichas=[]
    for y in objetivos:
        nombre=nm[y]; v=Z[:,y]; tr=np.isfinite(v)
        if not tr.any() or nombre not in sd: continue
        m,s=mu[nombre],sd[nombre]
        huecos=ish & ~tr
        disp=np.isfinite(Z[huecos if huecos.any() else ish]).mean(axis=0)
        valores={}
        def anotar(clave,pred,cols,detalle=None):
            with np.errstate(over="ignore",under="ignore"):
                pred_mM=np.exp(m+s*pred)
            pred_mM[~np.isfinite(pred_mM)|(pred_mM<=0)]=np.nan
            valores[clave]=pred_mM
            if diagnostico:
                fichas.append(dict(objetivo=nombre,modelo=clave,atributos=json.dumps(nm[cols].tolist()),
                                  rho_train=json.dumps(r[y,cols].tolist()),pares=json.dumps(n[y,cols].tolist()),
                                  **(detalle or {})))
        anotar("mediana",np.repeat(np.median(v[tr]),len(test)),[])
        for politica,(minimo,umbral) in POLITICAS.items():
            listas=candidatos(r,n,disp,y,tipos,etiqueta,minimo,umbral)
            for panel,bloques in PANELES.items():
                for p in ([1,2] if len(bloques)==1 else [len(bloques)]):
                    cols=elegir(listas,y,r,n,bloques,minimo,p)
                    if not cols: continue
                    ajustado=ajustar(Z[:,cols],v,Q[:,cols],m,s)
                    if ajustado:
                        pred,detalle=ajustado
                        anotar(f"ols/{panel}/{p}/{politica}",pred,cols,detalle)
            if politica=="explorar" and listas["met"]:
                cols=listas["met"][:3]
                a=np.column_stack([v,Z[:,cols]])
                consulta=np.column_stack([np.full(len(test),np.nan),Q[:,cols]])
                for key,modelo in referencias().items():
                    if key=="mediana": continue
                    if tr.sum()<4: continue
                    with warnings.catch_warnings(record=True) as avisos:
                        warnings.simplefilter("always",ConvergenceWarning)
                        pred=modelo.fit(a).transform(consulta)[:,0]
                    # No tratar una sustitución automática sin donantes como soporte.
                    compartido=(np.isfinite(Q[:,cols]).astype(int) @ np.isfinite(Z[tr][:,cols]).T.astype(int))>0
                    pred[compartido.sum(axis=1)<(3 if key=="knn" else 1)]=np.nan
                    anotar(key,pred,cols,dict(aviso_convergencia=any(issubclass(w.category,ConvergenceWarning) for w in avisos)))
        marco=pd.DataFrame(valores,index=test)
        marco["muestra"]=test; marco["objetivo"]=nombre; marco["media_log"]=m; marco["escala_log"]=s
        paquetes.append(marco)
    return pd.concat(paquetes,ignore_index=True),pd.DataFrame(fichas)


def seleccionar(tabla):
    """Reglas por objetivo a partir de errores fuera del ajuste interno."""
    reglas=[]
    for nombre,t in tabla.groupby("objetivo"):
        med=t.mediana
        for col in t.columns:
            if not (col in ("mediana","knn","iterativo") or col.startswith("ols/")): continue
            sel=t[col].notna() & t.verdad.notna() & med.notna()
            a=t[sel]
            if len(a)<4: continue
            err=(a[col]-a.verdad).abs()
            maximos=err.groupby(a.grupo).max().sort_values()
            k=math.ceil(.9*(len(maximos)+1))
            if k>len(maximos):continue
            radio=maximos.iloc[k-1]
            mae=err.groupby(a.grupo).mean().mean()
            dif=err-(a.mediana-a.verdad).abs()
            dg=dif.groupby(a.grupo).mean()
            if col!="mediana" and (sel.sum()<.7*(t.verdad.notna() & med.notna()).sum()
                    or not dg.mean() < -dg.sem() or (dif.groupby(a.interno).mean()<0).sum()<2):
                continue
            reglas.append(dict(objetivo=nombre,modelo=col,radio=radio,mae_interno=mae,
                               n=len(a),grupos=len(maximos),ganancia=-dg.mean()))
    return pd.DataFrame(reglas,columns=["objetivo","modelo","radio","mae_interno","n","grupos","ganancia"])


def aplicar(t,reglas,iqr):
    t=t.copy();t["regla"]=np.nan;t["radio"]=np.nan;t["eleccion"]="abstencion"
    if reglas.empty:return t
    for y,rs in reglas.groupby("objetivo"):
        if not np.isfinite(iqr.get(y,np.nan)) or iqr[y]<=0:continue
        rs=rs.assign(control=rs.modelo.eq("mediana")).sort_values(["control","ganancia","modelo"],ascending=[True,False,True])
        for f in rs.itertuples():
            if f.modelo not in t or f.radio>2*iqr[y]:continue
            ix=t.objetivo.eq(y)&t.regla.isna()&t[f.modelo].notna()
            t.loc[ix,"regla"]=t.loc[ix,f.modelo];t.loc[ix,"radio"]=f.radio;t.loc[ix,"eleccion"]=f.modelo
    return t


def tarea(args):
    fold,esc,train,test,internas=args
    with threadpool_limits(limits=1):
        x,tipo,etiqueta,meta,original=cargar()
        base=meta.index[meta.cohorte.eq("Ishii_principal")]
        aux=meta.index[meta.dataset_id.eq("MMC2")] if esc=="B" else base[:0]
        objetivos=np.flatnonzero(tipo.eq("intracellular") & ~tipo.index.str.startswith("MMC2:"))
        tipos=tipo.map(lambda v: "met" if v in ("intracellular","extracellular") else
                       "prot" if v=="proteina" else "flujo" if v.startswith("flujo") else "otro")
        # Identidades nominales duplicadas no actúan como predictores del mismo objetivo.
        etiquetas=etiqueta.astype(str).str.lower().to_numpy()
        for f in ("comun:",):
            for par in pd.read_csv(RAIZ/"auditoria/homologacion_maestra.csv").query("fila_elegida_ishii==True").itertuples():
                etiquetas[x.columns.get_loc(f+par.metabolito)]=par.original_label.lower()
        def predecir(a,b,diag=False):
            t,d=evaluar(x,tipos,etiquetas,a.append(aux),b,base,objetivos,diag)
            ri=original.index.get_indexer(t.muestra); ci=original.columns.get_indexer(t.objetivo)
            t["verdad"]=original.to_numpy()[ri,ci]
            t["grupo"]=t.muestra.map(meta.grupo)
            # El denominador incluye también objetivos sin suficientes datos para ajustar.
            verdad=original.iloc[:, original.columns.isin(x.columns[objetivos])].loc[b]
            todos=verdad.where(verdad>0).stack().rename("verdad").reset_index()
            todos.columns=["muestra","objetivo","verdad"]
            t=todos.merge(t.drop(columns=["verdad","grupo"]),on=["muestra","objetivo"],how="left",validate="1:1")
            t["grupo"]=t.muestra.map(meta.grupo)
            return t,d
        ii=[]
        for i,(a,b) in enumerate(internas):
            t,_=predecir(a,b);ii.append(t.assign(interno=i))
        reglas=seleccionar(pd.concat(ii,ignore_index=True))
        t,d=predecir(train,test,True)
        iqr=original.loc[train].quantile(.75)-original.loc[train].quantile(.25)
        t=aplicar(t,reglas,iqr)
        return t.assign(fold=fold,escenario=esc),d.assign(fold=fold,escenario=esc),reglas.assign(fold=fold,escenario=esc)


def ejecutar():
    CARPETA.mkdir(parents=True,exist_ok=True)
    x,tipo,_,meta,_=cargar()
    print("Mapa descriptivo",flush=True)
    mapa(CARPETA,x,tipo,meta)
    ids=meta.index[meta.cohorte.eq("Ishii_principal")]
    tareas=[]
    for f,(tr,te) in enumerate(particiones(ids,meta.grupo,5)):
        internas=list(particiones(tr,meta.grupo,3))
        for esc in ("A","B"):tareas.append((f,esc,tr,te,internas))
    salidas=[[],[],[]]
    with ProcessPoolExecutor(4) as pool:
        for res in pool.map(tarea,tareas):
            print("Finalizado",res[0].fold.iloc[0],res[0].escenario.iloc[0],flush=True)
            for dst,t in zip(salidas,res):dst.append(t)
    pred,coef,reglas=[pd.concat(ts,ignore_index=True) for ts in salidas]
    for n,t in [("predicciones",pred),("coeficientes",coef),("reglas_internas",reglas)]:
        t.to_csv(CARPETA/(n+".csv.gz"),index=False)
    from .informe_estudio import catalogo_final, resumir
    resumir(CARPETA,pred,coef)
    catalogo_final(CARPETA,pred)


if __name__=="__main__":
    ejecutar()
