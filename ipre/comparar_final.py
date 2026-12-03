"""Cambios de la serie objetivo en los mismos 30 cultivos; conserva las mediciones."""
import numpy as np
import pandas as pd


def describir(s):
    v = s.dropna()
    q1, q3 = v.quantile([.25, .75])
    iqr = q3-q1
    return dict(n=len(v), faltantes=int(s.isna().sum()), porcentaje_faltante=100*s.isna().mean(),
                media=v.mean(), mediana=v.median(), varianza=v.var(), sd=v.std(), iqr=iqr,
                asimetria=v.skew() if v.nunique() > 1 else np.nan, minimo=v.min(), maximo=v.max(),
                fuera_cercas_1_5_IQR=int(((v < q1-1.5*iqr) | (v > q3+1.5*iqr)).sum())
                if len(v) >= 4 else np.nan)


def etapas(serie):
    obs = serie.observado_mM
    def con(mascara):
        return obs.fillna(serie.final_mM.where(mascara))
    resultados = {"pre": obs,
                  "post_especificas": con(serie.estado.eq("estimacion_especifica")),
                  "post_medianas": con(serie.estado.eq("sustitucion_general")),
                  "post": serie.final_mM,
                  "post_sin_estimaciones_fuera_de_rango": con(
                      ~serie.advertencia.eq("fuera_del_rango_observado_Ishii"))}
    metodos = serie.loc[serie.estado.eq("estimacion_especifica"), "metodo"].dropna().unique()
    if len(metodos) > 1:
        for metodo in metodos:
            resultados["post_"+metodo] = con(serie.metodo.eq(metodo))
    return resultados


def estadisticas(serie):
    return pd.DataFrame([dict(etapa=etapa, escala=u, **describir(s if u == "mM" else np.log(s.where(s>0))))
                         for etapa, s in etapas(serie).items() for u in ["mM", "ln_mM"]])


def correlaciones(serie, x, cols):
    filas = []
    for etapa, s in etapas(serie).items():
        for c in cols:
            par = pd.concat([s.rename("y"), x[c].reindex(s.index).rename("x")], axis=1).dropna()
            r = par.y.corr(par.x, method="spearman") if len(par)>=3 and par.nunique().min()>1 else np.nan
            filas.append(dict(predictor=c, etapa=etapa, n_pares=len(par), rho=r))
    return pd.DataFrame(filas, columns=["predictor", "etapa", "n_pares", "rho"])


def cambios_estadisticos(serie):
    tabla = estadisticas(serie)
    medidas = list(tabla.columns.difference(["etapa", "escala"], sort=False))
    t = tabla.melt(id_vars=["escala", "etapa"], value_vars=medidas,
                   var_name="estadistico", value_name="valor")
    t = t.pivot(index=["escala", "estadistico"], columns="etapa", values="valor").reset_index()
    t["delta"] = t.post-t.pre
    t["delta_pct"] = 100*t.delta/t.pre.where(t.pre.abs() > 1e-12)
    return t


def cambios_correlacion(serie, x, cols):
    t = correlaciones(serie, x, cols)
    columnas = [nombre+"_"+etapa for nombre in ["n_pares", "rho"] for etapa in etapas(serie)]
    pares = t.pivot(index="predictor", columns="etapa", values=["n_pares", "rho"])
    pares.columns = ["_".join(c) for c in pares.columns]
    pares = pares.reindex(columns=columnas).reset_index()
    pares["delta_rho"] = pares.rho_post-pares.rho_pre
    pares["delta_rho_pct"] = 100*pares.delta_rho/pares.rho_pre.where(pares.rho_pre.abs() > 1e-12)
    return pares
