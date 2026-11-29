"""Selección interna por objetivo y evaluación pareada externa, con abstenciones explícitas."""
from itertools import combinations
import math

import numpy as np
import pandas as pd

from protocolo.comparacion import bootstrap
from protocolo.datos import PRIV, leer_matriz
from protocolo.estrategias import error_estandar
from protocolo.validar import leer_split, particiones

from .asociaciones import SALIDA
from .atributos import ESTRATEGIAS, METODOS

BASE = "Ponderada"
FAMILIAS = {"KNN": ("KNN3", "KNN5"), "Iterativo": ("Iterativo",), "BayesianRidge": ("BayesianRidge",)}
CLAVE = ["fold", "evento"]


def leer(fold, ish, meta, train):
    q, anterior = leer_split(fold, ish, meta)
    q["IQR"] = q.objetivo.map(train.quantile(.75) - train.quantile(.25))
    p = pd.read_csv(SALIDA/"particiones"/fold/"pred.csv.gz")
    cols = ["evento","objetivo","estrategia","metodo","pred","motivo","n_atributos","sd_Bayes_mM"]
    # Los modelos previos siguen usando su orden original de columnas.
    p = p[cols].merge(q,on=["evento","objetivo"],validate="many_to_one")
    antiguo = anterior[anterior.opcion.eq("A_amplio")]
    old = q.merge(pd.DataFrame({"metodo":["Mediana","KNN3","KNN5","Iterativo"]}),how="cross")
    old = old.merge(antiguo[["evento","metodo","pred","motivo"]],on=["evento","metodo"],how="left",
                    validate="one_to_one")
    old["estrategia"] = "Original"
    old["motivo"] = old.motivo.fillna("objetivo_no_elegible")
    return pd.concat([p, old], ignore_index=True)


def aprender(t):
    """Cada objetivo tiene un voto por cultivo en la máscara individual. K y panel se eligen juntos."""
    filas = []
    for y, g in t[t.tipo.eq("individual")].groupby("objetivo"):
        w = g.pivot(index=["fold","evento","grupo"],columns=["metodo","estrategia"],values="pred")
        verdad = g.drop_duplicates(CLAVE).set_index(["fold","evento","grupo"]).verdad.reindex(w.index)
        error = w.sub(verdad,axis=0).abs()
        for familia, metodos in FAMILIAS.items():
            ref = (metodos[0], BASE)
            elegida = ref
            razon = "sin_mejora_interna_con_soporte"
            candidatos = []
            if ref not in error:
                filas.append((y,familia,*ref,"sin_control",0,0,0,np.nan))
                continue
            denominador = error[ref].notna().sum()
            for met in metodos:
                for estrategia in ESTRATEGIAS:
                    clave = (met,estrategia)
                    if clave == ref or clave not in error:
                        continue
                    par = pd.DataFrame(dict(c=error[clave],r=error[ref])).dropna()
                    grupos = par.index.get_level_values("grupo")
                    if len(par)<max(10,math.ceil(.95*denominador)) or grupos.nunique()<5:
                        continue
                    delta = par.c - par.r
                    bl = delta.groupby(level="fold").mean()
                    if len(bl)<2 or (bl < -1e-12).sum()<2 or delta.mean()>=-error_estandar(delta,grupos)-1e-12:
                        continue
                    candidatos.append((clave,par.index))
            n = ng = nb = 0
            mejora = np.nan
            if candidatos:
                # Todos los finalistas se ordenan en UNA intersección, no en poblaciones diferentes.
                indice = error[ref].dropna().index
                for _, i in candidatos:
                    indice = indice.intersection(i)
                ng = indice.get_level_values("grupo").nunique()
                nb = indice.get_level_values("fold").nunique()
                n = len(indice)
                if n>=max(10,math.ceil(.95*denominador)) and ng>=5 and nb>=2:
                    finalistas = []
                    for clave,_ in candidatos:
                        d = error.loc[indice,clave]-error.loc[indice,ref]
                        if (d.groupby(level="fold").mean() < -1e-12).sum()>=2 and d.mean() < -error_estandar(
                                d,indice.get_level_values("grupo"))-1e-12:
                            finalistas.append((float(d.mean()),clave))
                    if finalistas:
                        mejora,elegida = min(finalistas)
                        razon = "mejora_interna_pareada"
            filas.append((y,familia,*elegida,razon,n,ng,nb,mejora))
    return pd.DataFrame(filas,columns=["objetivo","familia","metodo","estrategia","razon","n_comunes",
                                       "grupos","bloques","delta_MAE_interno_mM"])


def aplicar_eleccion(t, reglas):
    filas = []
    for familia, metodos in FAMILIAS.items():
        g = t[t.metodo.isin(metodos) & t.estrategia.isin(ESTRATEGIAS)]
        claves = g[["objetivo"]].drop_duplicates().merge(
            reglas[reglas.familia.eq(familia)][["objetivo","metodo","estrategia"]],on="objetivo",how="left")
        claves["metodo"] = claves.metodo.fillna(metodos[0])
        claves["estrategia"] = claves.estrategia.fillna(BASE)
        z = g.merge(claves,on=["objetivo","metodo","estrategia"],validate="many_to_one")
        z["metodo_aplicado"],z["estrategia_aplicada"] = z.metodo,z.estrategia
        z["metodo"],z["estrategia"] = familia,"Anidada"
        filas.append(z)
    return pd.concat(filas,ignore_index=True)


def radios_internos(internas, nivel=.90):
    """Máximo error por perturbación y cuantil discreto por objetivo, método y tipo de máscara."""
    llaves = ["objetivo","metodo","estrategia","tipo"]
    z = internas[internas.pred.notna()].copy()
    z["abs"] = (z.pred-z.verdad).abs()
    grupos = z.groupby(llaves+["grupo"],observed=True)["abs"].max()
    def cuantil(x):
        k = math.ceil((len(x)+1)*nivel)
        return np.sort(x.to_numpy())[k-1] if k<=len(x) else np.nan
    return grupos.groupby(level=llaves).agg(radio_mM=cuantil,n_grupos_cal="size").reset_index()


def calcular(t, disponible):
    err = t.pred - t.verdad
    validos = t.loc[err.notna()]
    con = t[t.lo_mM.notna() & t.hi_mM.notna()]
    ancho = con.hi_mM-con.lo_mM
    iqr = t.IQR.where(t.IQR>1e-12)
    return dict(intentos=disponible, n_comparadas=len(t), predichas=int(err.count()),
        faltan=disponible-int(err.count()), cobertura=err.count()/disponible if disponible else np.nan,
        n_grupos=validos.grupo.nunique(), n_objetivos=validos.objetivo.nunique(),
        MAE_mM=err.abs().mean(), MAE_macro_mM=err.abs().groupby(t.objetivo).mean().mean(),
        RMSE_mM=np.sqrt((err**2).mean()), sesgo_mM=err.mean(), MAE_IQR=(err.abs()/iqr).mean(),
        n_IQR=(err.abs()/iqr).count(), SD_MAE_grupos=err.abs().groupby(t.grupo).mean().std(),
        mediana_n_atributos=validos.n_atributos.median() if validos.n_atributos.notna().any() else np.nan,
        con_intervalo=len(con), grupos_con_intervalo=con.grupo.nunique(),
        disponibilidad_intervalo=len(con)/disponible if disponible else np.nan,
        cobertura_intervalo=con.verdad.between(con.lo_mM,con.hi_mM).mean(),
        ancho_mediano_mM=ancho.median())


def estabilidad(planes):
    z = planes[planes.fold.str.fullmatch(r"E\d+")].fillna("")
    filas = []
    for (y,s),g in z.groupby(["objetivo","estrategia"]):
        sets = [set(v.split("|"))-{""} for v in g.atributos]
        disponibles = [set(v.split("|"))-{""} if el else set() for v,el in zip(g.disponibles,g.objetivo_elegible)]
        jaccard = [len(a&b)/len(a|b) for a,b in combinations(sets,2) if a|b]
        for x in sorted(set().union(*disponibles)):
            n=sum(x in a for a in sets)
            posible=sum(x in a for a in disponibles)
            filas.append((y,s,x,n,posible,len(g),n/len(g),n/posible,
                          np.mean(jaccard) if jaccard else np.nan))
    return pd.DataFrame(filas, columns=["objetivo","estrategia","atributo","selecciones","particiones_elegible",
                             "particiones","frecuencia_total","frecuencia_si_elegible","Jaccard_medio_panel"])


def resumir(z):
    resultados, comparaciones = [], []
    objetivos = []
    for (vista,tipo), t in z.groupby(["vista","tipo"]):
        base = t[t.estrategia.eq("Original")]
        for (m,s),g in t.groupby(["metodo","estrategia"]):
            resultados.append(dict(vista=vista,tipo=tipo,metodo=m,estrategia=s,**calcular(g,len(g))))
            if s in ("Anidada","Ponderada","Original"):
                for y,h in g.groupby("objetivo"):
                    objetivos.append(dict(vista=vista,tipo=tipo,objetivo=y,metodo=m,estrategia=s,**calcular(h,len(h))))
            # La regla publicada compara incluso auxiliares. El control canónico aísla el cambio de panel.
            refs = [(base[base.metodo.eq(m if m!="KNN" else "KNN3")],"Original_fijo"),
                    (t[(t.estrategia==BASE)&(t.metodo==(m if m!="KNN" else "KNN3"))],"Ponderada_canonica"),
                    (base[base.metodo.eq("Regla")],"Regla_original")]
            for b,nombre in refs:
                if b.empty:
                    continue
                par = g.merge(b[CLAVE+["pred","lo_mM","hi_mM"]],on=CLAVE,suffixes=("","_ref"),validate="one_to_one")
                cond = par.pred.notna() & par.pred_ref.notna()
                u = par[cond]
                d = (u.pred-u.verdad).abs()-(u.pred_ref-u.verdad).abs()
                lo,hi = bootstrap(d,u.grupo) if len(d) else (np.nan,np.nan)
                pi = u.dropna(subset=["lo_mM","lo_mM_ref","hi_mM","hi_mM_ref"])
                comparaciones.append(dict(vista=vista,tipo=tipo,metodo=m,estrategia=s,referencia=nombre,
                    intentos=len(par),n_comunes=len(u),n_grupos=u.grupo.nunique(),
                    solo_candidato=(par.pred.notna()&par.pred_ref.isna()).sum(),
                    solo_control=(par.pred.isna()&par.pred_ref.notna()).sum(),
                    MAE_mM=(u.pred-u.verdad).abs().mean(),MAE_control_mM=(u.pred_ref-u.verdad).abs().mean(),
                    delta_MAE_mM=d.mean(),IC95_delta_inf=lo,IC95_delta_sup=hi,
                    intervalos_comunes=len(pi),cobertura_PI=pi.verdad.between(pi.lo_mM,pi.hi_mM).mean(),
                    cobertura_PI_control=pi.verdad.between(pi.lo_mM_ref,pi.hi_mM_ref).mean(),
                    delta_ancho_mediano_mM=((pi.hi_mM-pi.lo_mM)-(pi.hi_mM_ref-pi.lo_mM_ref)).median()))
    pd.DataFrame(resultados).to_csv(SALIDA/"spearman_threshold_analysis.csv",index=False)
    pd.DataFrame(comparaciones).to_csv(SALIDA/"baseline_vs_spearman.csv",index=False)
    pd.DataFrame(objetivos).to_csv(SALIDA/"desempeno_por_objetivo.csv",index=False)


def ejecutar():
    ish, meta = leer_matriz("ishii"), leer_matriz("metadatos")
    splits, externas = particiones(ish,meta)
    decisiones, resultados = [], []
    for nombre in [*externas,"F"]:
        internas = pd.concat([leer(f"{nombre}_i{i}",ish,meta,ish.loc[splits[f"{nombre}_i{i}"][0]])
                              for i in range(3)],ignore_index=True)
        reglas = aprender(internas)
        decisiones.append(reglas.assign(particion=nombre))
        if nombre=="F":
            continue
        t = leer(nombre,ish,meta,ish.loc[splits[nombre][0]])
        radio = radios_internos(internas)
        t = t.merge(radio,on=["objetivo","metodo","estrategia","tipo"],how="left",validate="many_to_one")
        t["lo_mM"] = (t.pred-t.radio_mM).clip(lower=0)
        t["hi_mM"] = t.pred+t.radio_mM
        t = pd.concat([t,aplicar_eleccion(t,reglas)],ignore_index=True)
        resultados.append(t)
    z = pd.concat(resultados,ignore_index=True)
    vieja = pd.read_csv(PRIV/"externas.csv.gz").rename(columns={"IQR_Ishii_train":"IQR"})
    vieja["metodo"],vieja["estrategia"]="Regla","Original"
    # El PI95 posterior del protocolo original se audita por separado, no se mezcla con PI90 residual.
    z=pd.concat([z,vieja],ignore_index=True)
    z["vista"] = np.where(z.fold.str.startswith("E"),"perturbacion","serie")
    z.to_csv(SALIDA/"predicciones_seleccion.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    resumir(z)
    planes=pd.concat([pd.read_csv(SALIDA/"particiones"/n/"atributos.csv",keep_default_na=False)
                      for n in splits],ignore_index=True)
    planes.to_csv(SALIDA/"spearman_feature_selection.csv",index=False)
    estabilidad(planes).to_csv(SALIDA/"feature_selection_stability.csv",index=False)
    pd.concat(decisiones,ignore_index=True).to_csv(SALIDA/"estrategia_interna_por_objetivo.csv",index=False)
