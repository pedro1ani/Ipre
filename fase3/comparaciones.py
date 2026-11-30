"""Describe el aporte en validación externa. Ninguna columna de esta tabla decide una imputación."""
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .diseno import BASE, KNN_BASE, MIN_G, MIN_N, MODELOS, guardar
from .metricas import CONTROL, FINAL, nombre_prueba, prueba_pareada

EJE = ["prueba", "objetivo", "perfil"]
CELDA = [*EJE, "grupo", "cultivo"]


def comparar_eventos(a, b):
    """Una casilla puede aparecer en varias máscaras: contar eventos y casillas por separado."""
    if not a.index.is_unique or not a.index.equals(b.index):
        raise ValueError("Las alternativas no comparten exactamente las mismas máscaras.")
    z = a[CELDA + ["verdad"]].copy()
    assert np.array_equal(a.verdad, b.verdad)
    alt = a.pred.notna()
    ref = b.disponible if "disponible" in b else b.pred.notna()
    z["comun"], z["solo_alt"], z["solo_ref"] = alt & ref, alt & ~ref, ref & ~alt
    z["disponible_alt"], z["disponible_ref"] = alt, ref
    for lado, tabla in [("alt", a), ("ref", b)]:
        for region in ["comun", "solo_"+lado]:
            ok = z[region]
            err = (tabla.sesgo_control if "sesgo_control" in tabla else tabla.pred-z.verdad).where(ok)
            absoluto = tabla.err_control.where(ok) if "err_control" in tabla else err.abs()
            con = ok & tabla.lo90.notna() & tabla.hi90.notna()
            pref = region+"_"+lado+"_"
            z[pref+"mae_mM"] = absoluto
            z[pref+"sesgo_mM"] = err
            z[pref+"fraccion_intervalo"] = con.astype(float).where(err.notna())
            z[pref+"acierto90"] = z.verdad.between(tabla.lo90, tabla.hi90).astype(float).where(con)
            z[pref+"ancho90_mM"] = (tabla.hi90-tabla.lo90).where(con)
    # "todos" es el conjunto completo, no la media de promedios de perfiles distintos.
    z = pd.concat([z, z.assign(perfil="todos")], ignore_index=True)
    eventos = z.groupby(EJE, observed=True)
    res = eventos[["comun", "solo_alt", "solo_ref", "disponible_alt", "disponible_ref"]].sum().add_prefix("eventos_")
    res["eventos_intentados"] = eventos.size()
    por_celda = z.groupby(CELDA, observed=True)
    cel = por_celda[[c for c in z if c.endswith(("_mM", "_acierto90", "_fraccion_intervalo"))]].mean()
    for c in ["comun", "disponible_alt", "disponible_ref"]:
        cel[c] = por_celda[c].any()
    cel["solo_alt"] = cel.disponible_alt & ~cel.disponible_ref
    cel["solo_ref"] = cel.disponible_ref & ~cel.disponible_alt
    # Para casillas estrictamente nuevas, tampoco cuenta una máscara alternativa de una casilla común.
    for lado in ["alt", "ref"]:
        for c in [c for c in cel if c.startswith("solo_"+lado+"_"+lado+"_")]:
            cel[c] = cel[c].where(cel["solo_"+lado])
    cel["delta"] = cel.comun_alt_mae_mM - cel.comun_ref_mae_mM
    cgrupo = cel.groupby(EJE)
    res["casillas_intentadas"] = cgrupo.size()
    for c in ["comun", "solo_alt", "solo_ref", "disponible_alt", "disponible_ref"]:
        res["casillas_"+c] = cgrupo[c].sum()
    res["casillas_ambas_en_mascaras_distintas"] = cgrupo.size() - (
        cgrupo.comun.sum()+cgrupo.solo_alt.sum()+cgrupo.solo_ref.sum()
        + (~cel.disponible_alt & ~cel.disponible_ref).groupby(EJE).sum())
    # Un voto por perturbación después de promediar las máscaras de cada medición.
    nums = [c for c in cel if c.endswith(("_mM", "_acierto90", "_fraccion_intervalo")) or c == "delta"]
    grupos = cel[nums].groupby([*EJE, "grupo"]).mean()
    res = res.join(grupos.groupby(EJE).mean().rename(columns={"delta": "delta_MAE_grupos_mM"}))
    res["delta_MAE_casillas_mM"] = cgrupo.delta.mean()
    res["grupos_comunes"] = grupos.delta.groupby(EJE).count()
    res["grupos_solo_alt"] = grupos.solo_alt_alt_mae_mM.groupby(EJE).count()
    for col in ["p_signos", "IC95_inf_mM", "IC95_sup_mM"]:
        res[col] = np.nan
    for k, d in grupos.delta.dropna().groupby(EJE):
        if res.at[k, "casillas_comun"] >= MIN_N and len(d) >= MIN_G:
            res.loc[k, ["p_signos", "IC95_inf_mM", "IC95_sup_mM"]] = prueba_pareada(d)
    return res.reset_index()


def aporte_por_objetivo(t, azar, mismas):
    pares = [(etiqueta, f"{alt}/{m}", f"{ref}/{m}") for m in MODELOS
             for etiqueta, alt, ref in [("reducir_panel", "M1", "M0"), ("agregar_proteinas", "M5", "M1"),
                                        ("proteinas_con_dominio", "M6", "M1"), ("filtrar_dominio", "M6", "M5")]]
    pares += [("regla_vs_KNN", FINAL, KNN_BASE), ("regla_vs_mediana", FINAL, BASE),
              ("regla_vs_control", FINAL, CONTROL)]
    grupos = {k: v.set_index(["fold", "evento"]).sort_index() for k, v in t.groupby("clave", sort=False)
              if k in {c for _, a, b in pares for c in (a, b)}}
    filas = []
    for contraste, alt, base in pares:
        z = comparar_eventos(grupos[alt], grupos[base])
        filas.append(z.assign(contraste=contraste, metodo=alt.split("/")[-1], alternativa=alt, referencia=base))
    # El control aleatorio promedia errores de paneles, nunca promedia predicciones para crear un modelo.
    def organizar(z):
        return z.assign(prueba=[nombre_prueba(k, v) for k, v in zip(z.fold, z.tipo)],
                        lo90=np.nan, hi90=np.nan).set_index(["fold", "evento"]).sort_index()

    z = organizar(azar)
    elegida = grupos[KNN_BASE].loc[z.index]
    ref = z.assign(disponible=z.n_controles.ge(32))
    comp = comparar_eventos(elegida, ref)
    filas.append(comp.assign(contraste="seleccion_vs_azar_tamano_igual", metodo="KNN3",
                             alternativa=KNN_BASE, referencia="40_paneles_aleatorios_3"))
    for metodo, tab in mismas.groupby("metodo"):
        z = organizar(tab)
        # Se presentan los conteos de entrenamiento en el archivo de detalle para cada máscara.
        for etiqueta, alt, base in [("proteinas_mismos_cultivos", "mixto_mismas_filas", "base_mismas_filas"),
                                    ("coste_de_exigir_proteinas", "base_mismas_filas", "base_sin_restriccion")]:
            comp = comparar_eventos(z.assign(pred=z[alt]), z.assign(pred=z[base]))
            filas.append(comp.assign(contraste=etiqueta, metodo=metodo, alternativa=alt, referencia=base))
    s = pd.concat(filas, ignore_index=True)
    s["q_BH"] = np.nan
    for _, ix in s[s.p_signos.notna()].groupby(["prueba", "perfil", "contraste", "metodo"]).groups.items():
        s.loc[ix, "q_BH"] = false_discovery_control(s.loc[ix, "p_signos"].to_numpy())
    datos = s.q_BH.notna()
    s["precision"] = np.select([~datos, s.q_BH.le(.05) & s.IC95_sup_mM.lt(0),
                                s.q_BH.le(.05) & s.IC95_inf_mM.gt(0)],
                               ["evidencia_insuficiente", "mejora_respaldada", "deterioro_respaldado"],
                               default="diferencia_no_concluyente")
    s["alcance"] = np.select([s.casillas_solo_alt.eq(0), s.grupos_solo_alt.lt(MIN_G) | s.casillas_solo_alt.lt(MIN_N)],
                             ["sin_casillas_nuevas", "extension_con_poco_respaldo"], default="extension_evaluable")
    s["patron"] = s.prueba.isin(["patrones", "serie_con_patrones"])
    sign = np.sign(s.delta_MAE_grupos_mM).mask(s.delta_MAE_grupos_mM.abs().lt(1e-12), 0)
    keys = ["patron", "objetivo", "perfil", "contraste", "metodo"]
    cambios = sign.groupby([s[c] for c in keys]).transform("nunique")
    s["signo_cambia_entre_disenos"] = (cambios > 1).where(
        sign.groupby([s[c] for c in keys]).transform("count").eq(2))
    guardar(s, "aporte_por_objetivo.csv")
    return s
