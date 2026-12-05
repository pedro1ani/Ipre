"""Evaluación global Ishii: reutiliza el protocolo individual sin modificarlo."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .completar import completar, disponibilidad
from .estudio import MEDIANA, ajustar_particion, validar
from .matriz import Base, RAIZ, identidad
from .seleccion import seleccionar_tres, tras_reajuste

POLITICA = "tolerancia_5"
ESTADOS = ["positiva", "cero_medido", "no_deteccion", "fuera_diseno", "otra_ausencia", "otro_valor"]
RESPUESTAS = ["estimacion_especifica", "sustitucion_general", "abstencion"]
TRAMOS = ["1-5", "6-14", "15-29"]


def caracterizar(base):
    """Una celda por serie Ishii y cultivo principal; conserva el código original."""
    ids = sorted(base.traza.loc[base.traza.fuente.eq("ISHII2007") &
                               base.traza.tipo.eq("intracellular"), "serie_modelo"].unique())
    filas, celdas = [], []
    for y in ids:
        t = disponibilidad(base, y).loc[base.principal].copy()
        v, c = t.observado_mM, t.codigo_original
        t["clase"] = np.select(
            [v.gt(0), v.eq(0), v.notna(), c.eq("not_detected_unspecified"),
             c.isin(["fuera_del_diseno", "fuera_diseno_fuente", "sin_corrida_de_serie",
                     "not_measured", "not_measured_by_design", "not_applicable"])],
            ["positiva", "cero_medido", "otro_valor", "no_deteccion", "fuera_diseno"],
            default="otra_ausencia")
        ident = identidad(base, y)
        n = int(v.gt(0).sum())
        candidatos = t.candidata & v.isna()
        t["elegible"] = candidatos & (ident != "requiere_revision")
        motivo = ("sin_positivos" if n == 0 else
                  "sin_no_detecciones_candidatas" if not candidatos.any() else
                  "identidad_pendiente" if ident == "requiere_revision" else "elegible")
        rec = t.clase.value_counts().reindex(ESTADOS, fill_value=0).to_dict()
        filas.append(dict(serie=y, nombre=base.series.at[y, "etiqueta"], identidad=ident,
                          motivo=motivo, **rec, candidatas_pre_identidad=int(candidatos.sum()),
                          faltantes_elegibles=int(t.elegible.sum())))
        celdas.append(t[["grupo", "codigo_original", "clase", "elegible"]]
                      .assign(serie=y).reset_index())
    s = pd.DataFrame(filas)
    c = pd.concat(celdas, ignore_index=True)
    s["tramo"] = pd.cut(s.positiva, [0, 5, 14, 29], labels=TRAMOS)
    assert s[ESTADOS].sum(axis=1).eq(len(base.principal)).all()
    assert s.faltantes_elegibles.sum() == c.elegible.sum()
    return s, c


def cobertura(series, aplicaciones):
    """Denominador: todos los faltantes elegibles, incluso sin regla."""
    s = series.loc[series.motivo.eq("elegible")].copy()
    a = aplicaciones.groupby(["serie", "estado"]).size().unstack(fill_value=0)
    a = a.reindex(index=s.serie, columns=RESPUESTAS, fill_value=0)
    s = s.join(a, on="serie")
    assert s[RESPUESTAS].sum(axis=1).equals(s.faltantes_elegibles)
    s["cobertura_total"] = (s.estimacion_especifica+s.sustitucion_general)/s.faltantes_elegibles
    s["cobertura_especifica"] = s.estimacion_especifica/s.faltantes_elegibles
    g = s.groupby("tramo", observed=False).agg(
        series=("serie", "size"), faltantes_elegibles=("faltantes_elegibles", "sum"),
        **{k:(k,"sum") for k in RESPUESTAS}).reset_index()
    for k in RESPUESTAS:
        g[k+"_fraccion"] = g[k]/g.faltantes_elegibles.replace(0, np.nan)
    return s, g


def pareadas(externas, alternativas):
    """Empareja regla y mediana A en el mismo bloque, cultivo y verdad."""
    a = externas.loc[externas.protocolo.eq(POLITICA)].reset_index()
    b = alternativas.loc[alternativas.id.eq(MEDIANA.id)].reset_index()
    claves = ["muestra", "bloque", "grupo", "verdad_mM"]
    t = a[claves+["pred_mM", "configuracion"]].rename(columns={"pred_mM":"regla_mM"})
    t = t.merge(b[claves+["pred_mM"]].rename(columns={"pred_mM":"mediana_mM"}),
                on=claves, how="left", validate="one_to_one")
    t["comun"] = np.isfinite(t.regla_mM) & np.isfinite(t.mediana_mM)
    t["error_regla_mM"] = (t.regla_mM-t.verdad_mM).abs()
    t["error_mediana_mM"] = (t.mediana_mM-t.verdad_mM).abs()
    return t


def resumen_error(t):
    p = t.loc[t.comun]
    a, b = p.error_regla_mM.mean(), p.error_mediana_mM.mean()
    delta = a-b
    return dict(positivos_ocultos=len(t), respondidos_regla=int(np.isfinite(t.regla_mM).sum()),
                respondidos_mediana=int(np.isfinite(t.mediana_mM).sum()), comunes=len(p),
                MAE_regla_mM=a, MAE_mediana_mM=b, delta_MAE_mM=delta,
                mejora_pct=100*(b-a)/b if b > 0 else np.nan,
                resultado=("sin_comparacion" if p.empty else "empate" if np.isclose(a,b,rtol=1e-9,atol=1e-12)
                           else "mejora" if a<b else "deterioro"))


def sensibilidad(t):
    """MAE micro sobre celdas comunes y macro de MAE por serie; sin reentrenar."""
    filas = []
    for nombre, g in [("todas", t), ("sin_trietanolamina", t.loc[~t.trietanolamina])]:
        resumen = resumen_error(g)
        por = pd.DataFrame([resumen_error(v) for _,v in g.groupby("serie")])
        validas = por.loc[por.comunes.gt(0)] if not por.empty else por
        resumen.update(escenario=nombre, series=len(por), series_comparables=len(validas),
                       MAE_macro_regla_mM=validas.MAE_regla_mM.mean() if len(validas) else np.nan,
                       MAE_macro_mediana_mM=validas.MAE_mediana_mM.mean() if len(validas) else np.nan)
        filas.append(resumen)
    return pd.DataFrame(filas)


def figuras(s, c, g, calidad, destino):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    orden = s.sort_values(["positiva","serie"]).serie
    cultivos = c[["muestra","grupo"]].drop_duplicates().sort_values(["grupo","muestra"])
    mapa = c.pivot(index="serie",columns="muestra",values="clase").reindex(index=orden,columns=cultivos.muestra)
    cod = mapa.apply(lambda col: col.map(dict(zip(ESTADOS,range(len(ESTADOS))))))
    fig, ax = plt.subplots(figsize=(13,10))
    colores = ["#32678f","#99cfe0","#e5a24c","#d3d3d3","#a36ca6","#be5149"]
    im = ax.imshow(cod.to_numpy(dtype=float), aspect="auto", interpolation="nearest",
                   cmap=ListedColormap(colores), vmin=-.5,vmax=len(ESTADOS)-.5)
    ax.set_xticks(range(len(cultivos)), cultivos.muestra, rotation=90, fontsize=7)
    ax.set_ylabel("Series ordenadas por número de positivos")
    ax.set_title("Disponibilidad original Ishii")
    cb = fig.colorbar(im, ax=ax, ticks=range(len(ESTADOS)))
    cb.ax.set_yticklabels(ESTADOS)
    fig.tight_layout()
    fig.savefig(destino/"mapa_faltantes.png",dpi=160)
    plt.close(fig)
    ax = g.set_index("tramo")[[k+"_fraccion" for k in RESPUESTAS]].plot.bar(stacked=True,figsize=(8,4))
    ax.set(ylabel="Fracción de faltantes elegibles",xlabel="Cultivos con positivos",ylim=(0,1))
    ax.legend(RESPUESTAS,fontsize=8)
    ax.figure.tight_layout()
    ax.figure.savefig(destino/"cobertura_tramos.png",dpi=160)
    plt.close(ax.figure)
    q = calidad.loc[calidad.comunes.gt(0)].sort_values("delta_MAE_mM")
    if len(q):
        fig, ax = plt.subplots(figsize=(9,4))
        ax.scatter(range(len(q)),q.delta_MAE_mM,s=12)
        ax.axhline(0,color="black",lw=1)
        ax.set(xlabel="Series ordenadas por diferencia de MAE",ylabel="MAE regla − mediana (mM)")
        fig.tight_layout()
        fig.savefig(destino/"delta_MAE_series.png",dpi=160)
        plt.close(fig)


def ejecutar(base=None, destino=RAIZ/"resultados"/"global_ishii", *, solo_caracterizar=False):
    base = Base() if base is None else base
    destino = Path(destino)
    destino.mkdir(parents=True,exist_ok=True)
    s,c = caracterizar(base)
    s.to_csv(destino/"caracterizacion_series.csv",index=False)
    c.to_csv(destino/"mapa_faltantes.csv",index=False)
    s.groupby("motivo").agg(series=("serie","size"),faltantes_elegibles=("faltantes_elegibles","sum"),
                             candidatas_pre_identidad=("candidatas_pre_identidad","sum")).to_csv(destino/"reconciliacion.csv")
    c.groupby(["grupo","clase","codigo_original"],dropna=False).size().rename("celdas").to_csv(destino/"faltantes_por_perturbacion.csv")
    c.groupby(["muestra","grupo","clase"],dropna=False).size().rename("celdas").to_csv(destino/"faltantes_por_cultivo.csv")
    esperado = pd.DataFrame({"indicador":["series_Ishii","series_elegibles","faltantes_elegibles"],
                             "referencia":[579,184,3128],
                             "calculado":[len(s),int(s.motivo.eq("elegible").sum()),int(s.faltantes_elegibles.sum())]})
    esperado["diferencia"] = esperado.calculado-esperado.referencia
    esperado.to_csv(destino/"control_recuentos.csv",index=False)
    print(esperado.to_string(index=False),flush=True)
    if solo_caracterizar:
        return destino
    aplicaciones, predicciones = [], []
    elegibles = s.loc[s.motivo.eq("elegible")]
    with threadpool_limits(limits=1):
        for i, row in enumerate(elegibles.itertuples(),1):
            y = row.serie
            print(f"{i}/{len(elegibles)} {y}",flush=True)
            externas, alternativas, *_ = validar(base,y)
            p = pareadas(externas,alternativas)
            p["serie"] = y
            p["nombre"] = row.nombre
            p["trietanolamina"] = bool(pd.Series([row.nombre,y]).str.contains(
                "triethanolamine|trietanolamina",case=False,regex=True).any())
            predicciones.append(p)
            planes, reglas, interna = seleccionar_tres(base,y,base.principal)
            consulta = base.principal[base.fisica.loc[base.principal,y].isna()]
            ajuste = ajustar_particion(base,y,base.principal,consulta,aplicacion=True)
            planes = tras_reajuste(planes,ajuste,interna,reglas)
            f = completar(base,y,planes[POLITICA],ajuste,disponibilidad(base,y))
            a = f.loc[f.candidata & f.cohorte.eq("Ishii_principal"),
                      ["grupo","estado","metodo","configuracion","motivo"]].reset_index()
            aplicaciones.append(a.assign(serie=y))
    a = pd.concat(aplicaciones,ignore_index=True)
    p = pd.concat(predicciones,ignore_index=True)
    cobertura_s,g = cobertura(s,a)
    calidad = pd.DataFrame([dict(serie=y,**resumen_error(v)) for y,v in p.groupby("serie")])
    calidad = elegibles[["serie","nombre","positiva","tramo"]].merge(calidad,on="serie",how="left",validate="one_to_one")
    assert calidad.comunes.notna().all()
    tri = p.loc[p.trietanolamina]
    tri_bloques = pd.DataFrame([dict(serie=y,bloque=b,**resumen_error(v))
                                for (y,b),v in tri.groupby(["serie","bloque"])],
                               columns=["serie","bloque",*resumen_error(p.iloc[:0]).keys()])
    for nombre,tabla in [("cobertura_series",cobertura_s),("cobertura_tramos",g),
                         ("aplicaciones",a),("metodos_por_serie",a.groupby(["serie","estado","metodo"],dropna=False).size().rename("celdas").reset_index()),
                         ("predicciones_pareadas",p),("calidad_series",calidad),
                         ("trietanolamina_bloques",tri_bloques),("trietanolamina_predicciones",tri),
                         ("sensibilidad_global",sensibilidad(p))]:
        tabla.to_csv(destino/(nombre+".csv"),index=False)
    figuras(s,c,g,calidad,destino)
    return destino


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--salida",type=Path,default=RAIZ/"resultados"/"global_ishii")
    parser.add_argument("--solo-caracterizar",action="store_true")
    args = parser.parse_args()
    print(ejecutar(destino=args.salida,solo_caracterizar=args.solo_caracterizar))
