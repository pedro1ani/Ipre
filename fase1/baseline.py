"""Inventario SQL de solo lectura y reproducción del control sobre las máscaras existentes."""
from contextlib import closing
import json
import sqlite3

import numpy as np
import pandas as pd

from auditoria.verificar import verificar
from protocolo import modelos
from protocolo.aplicar import comprobar
from protocolo.datos import PRIV, PUB, RAIZ, SEMILLA, guardar_json, huella, leer_matriz
from protocolo.diseno import elegibilidad
from protocolo.validar import leer_split, particiones, seleccionar, versiones
from .asociaciones import SALIDA
from .control_reglas import reproducir_reglas


def inventario_sql():
    """Todas las tablas/vistas, más inventario por analito, cohorte, unidad y variable de tasas."""
    filas = []
    for rel in ("data/concentraciones_mM.db","sources/ecoli_auditada_v3.db"):
        with closing(sqlite3.connect((RAIZ/rel).as_uri()+"?mode=ro",uri=True)) as db:
            tablas = db.execute("SELECT name,type FROM sqlite_master WHERE type IN ('table','view') "
                                "AND name NOT LIKE 'sqlite_%' ORDER BY name").fetchall()
            for nombre,tipo in tablas:
                tq = '"'+nombre.replace('"','""')+'"'
                cols = [f[1] for f in db.execute(f"PRAGMA table_info({tq})")]
                n = db.execute(f"SELECT count(*) FROM {tq}").fetchone()[0]
                categoria = ("flujo" if "flux" in nombre.lower() else "reaccion_o_mapa" if "reaction" in nombre.lower()
                             else "proteina" if "protein" in nombre.lower() else "fisiologia" if "physio" in nombre.lower()
                             else "condicion" if "sample" in nombre.lower() or "condition" in nombre.lower()
                             else "metabolito" if "metabol" in nombre.lower() else "documental")
                filas.append(dict(base=rel,tabla=nombre,tipo=tipo,categoria=categoria,filas=n,
                                  campos="|".join(cols),nivel="objeto_sql"))
                if nombre=="audit_measurements_readable":
                    campos=["dataset_id","entity_type","analyte_id","unit_original"]
                    if "compartment" in cols:
                        campos.append("compartment")
                    campos_sql=",".join(campos)
                    q=f"SELECT {campos_sql},count(*) AS filas,count(value_original) AS medidos, "+ \
                      "count(DISTINCT CASE WHEN value_original IS NOT NULL THEN sample_key END) AS identificadores "+ \
                      f"FROM {tq} GROUP BY {campos_sql}"
                    for d in pd.read_sql(q,db).to_dict("records"):
                        filas.append(dict(base=rel,tabla=nombre,nivel="analito",**d))
                if categoria in ("flujo","fisiologia","condicion") and tipo=="table":
                    # Solo se cuentan valores numéricos que la tabla registra; una reacción anotada no es un flujo.
                    campos=[c for c in ("dataset_id","variable_original","reaction_id","flux_id","unit","units","unit_original") if c in cols]
                    valor=next((c for c in ("value","flux_value","flux","value_original","growth_rate") if c in cols),None)
                    if valor:
                        group=",".join(campos)
                        sel=(group+",") if group else ""
                        q=f"SELECT {sel}count(*) AS filas,count({valor}) AS medidos FROM {tq}"+(f" GROUP BY {group}" if group else "")
                        for d in pd.read_sql(q,db).to_dict("records"):
                            filas.append(dict(base=rel,tabla=nombre,nivel="disponibilidad",categoria=categoria,**d))
    for carpeta,archivo,nivel in [("fisiologia","inventario.csv","tasa_o_flujo_documentado"),
                                  ("proteinas/detalle","inventario_proteico.csv","proteina_por_cultivo")]:
        for d in pd.read_csv(PRIV/carpeta/archivo).to_dict("records"):
            filas.append(dict(nivel=nivel,tabla=carpeta+"/"+archivo,**d))
    tasas=pd.read_csv(RAIZ/"estudios_complementarios"/"tasas_documentadas.csv")
    for d in tasas.to_dict("records"):
        filas.append(dict(nivel="fuente_de_tasa",tabla="tasas_documentadas.csv",**d))
    meta=leer_matriz("metadatos")
    for indice,f in meta.iterrows():
        filas.append(dict(nivel="condicion_modelada_o_sensibilidad",tabla="metadatos",sample_key=indice,**f.to_dict()))
    return pd.DataFrame(filas)


def verificar_mascaras(ish,meta):
    cierre=json.loads((PRIV/"congelado.json").read_text())
    divisiones,externas=particiones(ish,meta)
    diseno=json.loads((PRIV/"diseno.json").read_text())
    from protocolo.diseno import consultas
    for fold,(tr,te) in divisiones.items():
        assert list(tr)==diseno["particiones"][fold]["train"] and list(te)==diseno["particiones"][fold]["test"]
        assert set(meta.loc[tr,"grupo"]).isdisjoint(meta.loc[te,"grupo"])
        path=PRIV/"particiones"/fold
        assert huella(path/"consultas.csv")==cierre["mascaras"][fold]
        nuevo=consultas(ish.loc[tr],ish.loc[te]).reset_index(drop=True)
        viejo=pd.read_csv(path/"consultas.csv")
        pd.testing.assert_frame_equal(nuevo,viejo,check_dtype=False)
        assert json.loads((path/"ok.json").read_text())["pred"]==huella(path/"pred.csv.gz")
    return divisiones,externas


def reconstruir_opciones(q,p):
    return p[p.opcion.eq("A_amplio")].pivot(index="evento",columns="metodo",values="pred").reindex(
        index=q.evento,columns=modelos.METODOS)


def validar_intervalos(ish):
    """Auditar predicciones con intervalo y recomputar sus cuantiles a partir de los sorteos."""
    intervalos=pd.read_csv(PRIV/"intervalos.csv.gz")
    clave=["fold","evento","objetivo"]
    assert not intervalos.duplicated(clave).any()
    externas=pd.read_csv(PRIV/"externas.csv.gz")
    reales=pd.read_csv(PRIV/"auditoria_huecos.csv").assign(fold="real")
    usadas=pd.concat([externas,reales],ignore_index=True)
    ok=usadas[usadas.clave.str.endswith("/Iterativo",na=False)&usadas.pred.notna()]
    assert set(map(tuple,ok[clave].to_numpy()))==set(map(tuple,intervalos[clave].to_numpy()))
    for (fold,y,op),g in ok.assign(op=ok.clave.str.split("/").str[0]).groupby(["fold","objetivo","op"]):
        path=PRIV/"posteriores"/fold/f"{y}__{op}.npz"
        with np.load(path,allow_pickle=False) as f:
            sorteos=f["valores"]
            assert np.isfinite(sorteos).all() and sorteos.min()>=0
            t=intervalos[intervalos.fold.eq(fold)].set_index("evento").loc[f["eventos"]]
            assert t.sorteos.eq(len(sorteos)).all()
            np.testing.assert_allclose(np.quantile(sorteos,[.025,.975],axis=0),
                                       t[["lo_mM","hi_mM"]].to_numpy().T,rtol=1e-11,atol=1e-12)
    t=externas.merge(intervalos[clave+["lo_mM","hi_mM"]],on=clave,how="left",validate="one_to_one")
    filas=[]
    for (vista,tipo),g in t.groupby([t.fold.str[0],t.tipo]):
        u=g[g.lo_mM.notna()]
        filas.append(dict(vista=vista,tipo=tipo,intentos=len(g),predicciones=g.pred.count(),
                          con_intervalo=len(u),dentro=u.verdad.between(u.lo_mM,u.hi_mM).sum(),
                          disponibilidad=len(u)/len(g),cobertura_empirica=u.verdad.between(u.lo_mM,u.hi_mM).mean(),
                          ancho_mediano_mM=(u.hi_mM-u.lo_mM).median()))
    pd.DataFrame(filas).to_csv(SALIDA/"baseline_intervalos.csv",index=False)


def ejecutar(procesos=4):
    SALIDA.mkdir(parents=True,exist_ok=True)
    n_sql=verificar()
    # Este control protege fuentes, código científico, orden, librerías y máscaras originales.
    comprobar()
    inventario_sql().to_csv(SALIDA/"auditoria_base_datos.csv",index=False)
    ish,meta=leer_matriz("ishii"),leer_matriz("metadatos")
    divisiones,externas=verificar_mascaras(ish,meta)
    reglas=json.loads((PRIV/"reglas.json").read_text())
    origen=pd.read_csv(PRIV/"externas.csv.gz",float_precision="round_trip").set_index(["fold","evento"])
    ensayos, atributos=[],[]
    max_diff=0.
    for fold in [*divisiones,"real"]:
        es_real=fold=="real"
        tr=ish if es_real else ish.loc[divisiones[fold][0]]
        carpeta=PRIV/"particiones"/fold
        aj=pd.read_csv(carpeta/"ajustes.csv",keep_default_na=False)
        q,p=leer_split(fold,ish,meta,con_verdad=not es_real)
        eleg=elegibilidad(tr,meta.grupo)
        correlacion=tr.corr(method="spearman",min_periods=5)
        for y in ish:
            candidatos=eleg.index[eleg.elegible].difference([y],sort=False)
            ymed=tr[y].dropna()
            pares=tr.loc[ymed.index,candidatos].count()
            rho=correlacion.loc[candidatos,y]
            rows=aj[aj.objetivo.eq(y)]
            if rows.empty:
                atributos.append(dict(fold=fold,objetivo=y,opcion="sin_ajuste",observaciones_y=len(ymed),
                    elegibles=len(candidatos),pares_suficientes=rho.count(),n_atributos=0))
            for f in rows.itertuples():
                cols=f.columnas.split("|")[1:]
                for met in modelos.METODOS:
                    usados=[] if met=="Mediana" else list(cols)
                    if met!="Mediana" and f.agregar:
                        usados.append(f.auxiliar)
                    valores=usados or [""]
                    for j,x in enumerate(valores,1):
                        atributos.append(dict(fold=fold,objetivo=y,opcion=f.opcion,metodo=met,atributo=x,
                            orden=j if x else 0,n_atributos=len(usados),observaciones_y=f.observados,grupos_y=f.grupos,
                            elegibles_Ishii_amplio=len(candidatos),pares_suficientes_Ishii_amplio=rho.count(),
                            n_pares_Ishii=pares.get(x,np.nan),rho_Ishii=rho.get(x,np.nan),
                            criterio=("univariado" if not x else "auxiliar_controlado" if x==f.auxiliar and f.agregar
                                      else "top3_abs_rho_por_fraccion_pareada"),
                            cultivos_ajuste=f.ids))
        if fold not in externas:
            continue
        fij=reconstruir_opciones(q,p)
        # Reajustar todos los controles metabólicos en los cultivos originales del fold.
        for f in aj[aj.opcion.eq("A_amplio")].itertuples():
            cols=f.columnas.split("|")
            qq=q[q.objetivo.eq(f.objetivo)]
            if not len(qq):
                continue
            train=ish.loc[f.ids.split("|"),cols].to_numpy()
            query=modelos.matriz_consultas(ish,qq,cols)
            metodos=modelos.METODOS if len(cols)>1 else ("Mediana",)
            fits=modelos.estimar(train,query,len(cols),metodos)
            for m,v in fits.items():
                antes=fij.loc[qq.evento,m].to_numpy()
                np.testing.assert_allclose(v[0],antes,rtol=2e-11,atol=1e-12,equal_nan=True)
                if np.isfinite(antes).any():
                    max_diff=max(max_diff,float(np.nanmax(np.abs(v[0]-antes))))
        z=seleccionar(q,p,reglas[fold]).set_index("evento")
        viejo=origen.loc[fold].reindex(z.index)
        np.testing.assert_allclose(z.pred,viejo.pred,atol=1e-12,equal_nan=True)
        for m in [*modelos.METODOS,"Regla_original"]:
            g=q.copy()
            g["metodo"]=m
            g["pred"]=z.pred.to_numpy() if m=="Regla_original" else fij[m].to_numpy()
            etapa=p[p.opcion.eq("A_amplio")&p.metodo.eq(m)].set_index("evento").motivo
            g["motivo"]=z.motivo.to_numpy() if m=="Regla_original" else g.evento.map(etapa).fillna("objetivo_sin_ajuste")
            g["IQR_train"]=g.objetivo.map(tr.quantile(.75)-tr.quantile(.25))
            ensayos.append(g)
    respaldos, comparado_archivo = reproducir_reglas(procesos)
    tabla=pd.concat([*ensayos, respaldos],ignore_index=True)
    tabla["prueba"]=np.where(tabla.fold.str.startswith("E"),"perturbacion","serie")
    tabla.to_csv(SALIDA/"baseline_predicciones.csv",index=False)
    pd.DataFrame(atributos).to_csv(SALIDA/"baseline_atributos.csv",index=False)
    metricas=[]
    for (pr,tipo),g in tabla.groupby(["prueba","tipo"]):
        w=g.pivot(index=["fold","evento"],columns="metodo",values="pred")
        comunes=w.dropna().index
        for m,t in g.groupby("metodo"):
            for alcance,u in [("disponible",t),("comun",t[t.set_index(["fold","evento"]).index.isin(comunes)])]:
                e=u.pred-u.verdad
                metricas.append(dict(prueba=pr,tipo=tipo,metodo=m,alcance=alcance,intentos_totales=len(t),
                    n_predichas=t.pred.count(),n_evaluadas=e.count(),cobertura=t.pred.notna().mean(),
                    n_grupos=u.loc[e.notna(),"grupo"].nunique(),MAE_mM=e.abs().mean(),
                    MAE_macro_mM=e.abs().groupby(u.objetivo).mean().mean(),RMSE_mM=np.sqrt(e.pow(2).mean()),
                    sesgo_mM=e.mean(),MAE_IQR=(e.abs()/u.IQR_train.where(u.IQR_train.gt(1e-12))).mean()))
    agregadas=pd.DataFrame(metricas)
    publicadas=pd.read_csv(PUB/"metricas.csv")
    cruces=[]
    for f in agregadas.itertuples():
        nombre="Regla" if f.metodo=="Regla_original" else "A_amplio/"+f.metodo
        alcance="mismas_celdas" if f.alcance=="comun" else "disponible"
        fila=publicadas[(publicadas.metodo==nombre)&(publicadas.alcance==alcance)&
                        (publicadas.prueba==f.prueba)&(publicadas.tipo==f.tipo)]
        if len(fila):
            v=fila.iloc[0]
            assert f.n_evaluadas==int(v.predicciones)
            np.testing.assert_allclose([f.MAE_mM,f.RMSE_mM,f.sesgo_mM],[v.MAE_mM,v.RMSE_mM,v.sesgo_mM],
                                       atol=1e-8,rtol=1e-7)
            cruces.append(dict(prueba=f.prueba,tipo=f.tipo,metodo=f.metodo,alcance=alcance,
                               n=f.n_evaluadas,MAE_recalculado=f.MAE_mM,MAE_publicado=v.MAE_mM))
    assert cruces
    pd.DataFrame(cruces).to_csv(SALIDA/"baseline_reproduccion.csv",index=False)
    por_objetivo=[]
    for (pr,tipo,m,y),u in tabla.groupby(["prueba","tipo","metodo","objetivo"]):
        e=u.pred-u.verdad
        por_objetivo.append(dict(prueba=pr,tipo=tipo,metodo=m,objetivo=y,alcance="por_objetivo_disponible",
                            intentos_totales=len(u),n_predichas=e.count(),n_evaluadas=e.count(),
                            cobertura=e.notna().mean(),n_grupos=u.loc[e.notna(),"grupo"].nunique(),
                            MAE_mM=e.abs().mean(),RMSE_mM=np.sqrt((e**2).mean()),sesgo_mM=e.mean(),
                            MAE_IQR=(e.abs()/u.IQR_train.where(u.IQR_train.gt(1e-12))).mean()))
    pd.concat([agregadas.assign(objetivo="TODOS"),pd.DataFrame(por_objetivo)],ignore_index=True).to_csv(
        SALIDA/"baseline_metricas.csv",index=False)
    candidatas,pr=leer_split("real",ish,meta,con_verdad=False)
    real=reconstruir_opciones(candidatas,pr).copy()
    real["Regla_original"]=pd.read_csv(PRIV/"auditoria_huecos.csv").set_index("evento").pred
    reglas_reales=pd.read_csv(PRIV/"revision"/"huecos.csv.gz")
    otras=["Respaldo_KNN", "Respaldo_interno", "Jerarquica"]
    for m in otras:
        real[m]=reglas_reales.loc[reglas_reales.estrategia.eq(m)].set_index("evento").pred
    real=real.join(candidatas.set_index("evento").objetivo)
    respuestas=[]
    for m in [*modelos.METODOS,"Regla_original",*otras]:
        for y,t in [("TODOS",real),*real.groupby("objetivo")]:
            respuestas.append(dict(metodo=m,objetivo=y,huecos=len(t),resueltas=int(t[m].count()),
                pendientes=int(t[m].isna().sum()),objetivos_con_huecos=t.objetivo.nunique(),
                objetivos_con_respuesta=t.loc[t[m].notna(),"objetivo"].nunique()))
    pd.DataFrame(respuestas).to_csv(SALIDA/"baseline_huecos_reales.csv",index=False)
    validar_intervalos(ish)
    fuentes=[RAIZ/"data/concentraciones_mM.db",RAIZ/"sources/ecoli_auditada_v3.db"]
    registro=json.loads((PRIV/"diseno.json").read_text())
    cfg=dict(commit_de_control="53cb09aba35289e265d4a8659f76d7588d4610cc",versiones_ejecucion=versiones(),
             versiones_publicadas=json.loads((PUB/"ejecucion.json").read_text())["version"],
             semilla_particiones=SEMILLA,semilla_posterior_inicial=SEMILLA+1000,
             sorteos_base=200,sorteos_proteina=100,bootstrap_agrupado=2000,unidad="mM",
             posiciones_SQL_cotejadas=n_sql,SQL_sha256={p.name:huella(p) for p in fuentes},
             control_error_maximo_reajuste_mM=max_diff,orden_cultivos=list(ish.index),orden_columnas=list(ish),
             observado=int(ish.count().sum()),huecos=int(ish.isna().sum().sum()),
             candidato_minimo=10,grupos_minimos=5,pares_minimos=5,predictores_visibles_minimos=2,
             donantes_minimos_KNN=3,k=[3,5],iteraciones=modelos.RONDAS,tolerancia=modelos.TOL,
             base_estricta="10 celdas, 5 grupos, 2 bloques; mejor que todos en al menos 2 bloques",
             mascara_sha256=json.loads((PRIV/"congelado.json").read_text())["mascaras"],
             particiones=registro["particiones"],huellas_entrenamiento=registro["entradas"],
             codigo_base=registro["codigo"],unidades_escalado="StandardScaler solo train; regreso a mM")
    cfg["ocho_estrategias_reajustadas"] = True
    cfg["contraste_con_ocho_predicciones_archivadas"] = comparado_archivo
    guardar_json(SALIDA/"baseline_config.json",cfg)
    pd.read_csv(PRIV/"auditoria_huecos.csv").groupby(["objetivo","estado"]).size().rename("huecos").to_csv(
        SALIDA/"abstencion_real_control.csv")
    return cfg
