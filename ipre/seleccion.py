"""Elección y calibración interna. No lee resultados ni medidas del bloque externo."""
import math
from itertools import combinations

import numpy as np
import pandas as pd

from .estudio import MEDIANA, OPCIONES, POR_ID, Opcion, ajustar_particion, particiones

MIN_GRUPOS = 9
NOMINAL = .90
MIN_COBERTURA = .70
BASE_PANEL = {"C6": "C1", "C7": "C1", "C8": "C1", "C9a": "C6", "C9b": "C8"}


def observaciones(base, y, ids):
    v = base.fisica.loc[ids, y]
    return pd.DataFrame({"verdad_mM": v.where(v > 0), "grupo": base.meta.loc[ids, "grupo"]})


def serie(tabla, clave):
    return tabla[clave] if clave in tabla else pd.Series(np.nan, index=tabla.index)


def parear(t, alt, ref):
    """Negativo indica menor error absoluto para la alternativa, sobre idénticas celdas."""
    a, b, y = serie(t, alt), serie(t, ref), t.verdad_mM
    ok = a.notna() & b.notna() & y.notna()
    ea, eb = (a[ok]-y[ok]).abs(), (b[ok]-y[ok]).abs()
    d = ea-eb
    grupos = d.groupby(t.grupo).mean()
    bloques = d.groupby(t.bloque).mean()
    return dict(n_comunes=int(ok.sum()), grupos_comunes=len(grupos), MAE_alt_mM=ea.mean(),
                MAE_ref_mM=eb.mean(), delta_MAE_mM=d.mean(), delta_grupos=grupos.mean(),
                SE_grupos=grupos.sem(), bloques_mejoran=int((bloques < 0).sum()),
                bloques_comunes=len(bloques), grupos_mejoran=int((grupos < 0).sum()),
                grupos_empeoran=int((grupos > 0).sum()),
                SD_MAE_grupos_alt_mM=ea.groupby(t.grupo).mean().std(),
                SD_MAE_grupos_ref_mM=eb.groupby(t.grupo).mean().std(),
                sesgo_alt_mM=(a[ok]-y[ok]).mean(),
                sesgo_ref_mM=(b[ok]-y[ok]).mean(), n_alt=int((a.notna() & y.notna()).sum()),
                n_ref=int((b.notna() & y.notna()).sum()))


def ventaja(c, minimo=4):
    return (c["n_comunes"] >= minimo and c["delta_grupos"] < -c["SE_grupos"]
            and c["bloques_mejoran"] >= 2)


def calibracion(errores, grupos):
    maximos = errores.groupby(grupos).max().dropna().sort_values()
    g = len(maximos)
    k = math.ceil(NOMINAL*(g+1))
    if k > g:
        return np.nan, np.nan
    radio = maximos.iloc[k-1]
    # Diagnóstico interno: al comprobar un grupo, su máximo no calibra su intervalo.
    kk = math.ceil(NOMINAL*g)
    if kk > g-1:
        return radio, np.nan
    otros = {i: maximos.drop(i).iloc[kk-1] for i in maximos.index}
    return radio, (errores <= grupos.map(otros)).mean()


def estabilidad(fichas, clave):
    conjuntos = [set(f[clave]["atributos"]) for f in fichas
                 if clave in f and "motivo" not in f[clave]]
    vals = [len(a & b)/len(a | b) for a, b in combinations(conjuntos, 2) if a | b]
    return float(np.mean(vals)) if vals else np.nan


def ordenar(tabla, filas):
    """Dentro de un error estándar pareado, prima la cobertura y la simplicidad."""
    if not filas:
        return []
    mejor = min(filas, key=lambda r: (r["MAE_grupos_mM"], r["id"]))
    equivalentes = []
    for r in filas:
        d = parear(tabla, r["id"], mejor["id"])
        if r is mejor or (d["grupos_comunes"] >= MIN_GRUPOS and d["delta_grupos"] <= d["SE_grupos"]):
            equivalentes.append(r)
    complejidad = {"mediana": 0, "ols": 1, "knn": 2, "iterativo": 3}
    def prioridad(r):
        op = POR_ID[r["id"]]
        est = r["estabilidad_atributos"]
        return (-r["n"], op.p, op.fuente, -(est if np.isfinite(est) else 0),
                complejidad[op.metodo], r["radio90_mM"], r["id"])
    return sorted(equivalentes, key=prioridad)


def seleccionar(base, y, train):
    verdad = observaciones(base, y, train).dropna(subset=["verdad_mM"])
    filas, partes, fichas = [], [], []
    suficientes = verdad.grupo.nunique() >= MIN_GRUPOS and verdad.verdad_mM.nunique() > 1
    if suficientes:
        for i, (tr, te) in enumerate(particiones(train, base.meta.grupo, 3)):
            ajuste = ajustar_particion(base, y, tr, te)
            partes.append(observaciones(base, y, te).assign(bloque=i).join(ajuste.pred))
            fichas.append(ajuste.fichas)
    t = (pd.concat(partes).dropna(subset=["verdad_mM"]) if partes
         else verdad.assign(bloque=-1))
    iqr = verdad.verdad_mM.quantile(.75) - verdad.verdad_mM.quantile(.25)
    for op in OPCIONES:
        c = op.id
        pred = serie(t, c).dropna()
        err = (pred-t.loc[pred.index, "verdad_mM"]).abs()
        gr = t.loc[err.index, "grupo"]
        radio, cob = calibracion(err, gr)
        n, total = len(err), len(t)
        m = parear(t, c, MEDIANA.id)
        motivo = "admisible"
        if not suficientes:
            motivo = "sin_verdades_Ishii_con_variacion_y_nueve_grupos"
        elif not n:
            motivo = ("MMC2_sin_objetivo_o_donantes_compatibles" if op.fuente == "B"
                      and not any(c in f and "motivo" not in f[c] for f in fichas)
                      else "sin_predicciones_con_soporte")
        elif not np.isfinite(radio) or not np.isfinite(cob):
            motivo = "grupos_insuficientes_para_calibrar_y_comprobar"
        elif n/total < (MIN_COBERTURA if op.p else .5):
            motivo = "cobertura_interna_insuficiente"
        elif not iqr > 0 or radio > 2*iqr:
            motivo = "intervalo_demasiado_amplio_para_Ishii"
        elif cob < NOMINAL:
            motivo = "cobertura_interna_del_intervalo_menor_al_90_pct"
        elif op.p and not ventaja(m):
            motivo = "sin_ventaja_estable_frente_a_mediana"
        elif op.fuente == "B" and not ventaja(parear(t, c, "control:"+c), minimo=10):
            motivo = "sin_ventaja_pareada_por_agregar_MMC2_al_mismo_panel"
        elif op.panel in BASE_PANEL:
            ref = Opcion(op.fuente, BASE_PANEL[op.panel], op.p-1, op.metodo, op.k).id
            if not ventaja(parear(t, c, ref)):
                motivo = "sin_ventaja_estable_al_agregar_familia"
        filas.append(dict(id=c, fuente=op.fuente, panel=op.panel, metodo=op.metodo, p=op.p,
                          k=op.k, n=n, intentos=total, grupos=gr.nunique(),
                          cobertura=n/total if total else np.nan, radio90_mM=radio,
                          cobertura_intervalo_interna_por_exclusion=cob, IQR_train_mM=iqr,
                          MAE_grupos_mM=err.groupby(gr).mean().mean(),
                          estabilidad_atributos=estabilidad(fichas, c), motivo=motivo,
                          delta_mediana_pareado_mM=m["delta_grupos"]))
    admisibles = [r for r in filas if r["motivo"] == "admisible"]
    especificas = [r for r in admisibles if r["p"]]
    plan = ordenar(t, especificas)[:1]
    if plan:
        libres = serie(t, plan[0]["id"]).isna()
        alternativas = [r for r in especificas if (libres & serie(t, r["id"]).notna()).any()]
        plan.extend(ordenar(t, alternativas)[:1])
    controles = [r for r in admisibles if not r["p"]]
    if controles:
        plan.extend(ordenar(t, controles)[:1])
    elegidas = [r["id"] for r in plan]
    for r in admisibles:
        if r["id"] not in elegidas:
            r["motivo"] = "admisible_sin_prioridad_o_sin_cobertura_adicional"
    return plan, pd.DataFrame(filas), t


def aplicar(plan, ajuste, ids):
    salida = pd.DataFrame(index=ids, columns=["configuracion", "pred_mM", "radio90_mM",
                                               "inferior_mM", "superior_mM", "prioridad"])
    for orden, regla in enumerate(plan, 1):
        c, radio = regla["id"], regla["radio90_mM"]
        p = serie(ajuste.pred, c).reindex(ids)
        ok = salida.pred_mM.isna() & p.notna()
        salida.loc[ok, "configuracion"] = c
        salida.loc[ok, "pred_mM"] = p[ok]
        salida.loc[ok, "radio90_mM"] = radio
        salida.loc[ok, "inferior_mM"] = (p[ok]-radio).clip(lower=0)
        salida.loc[ok, "superior_mM"] = p[ok]+radio
        salida.loc[ok, "prioridad"] = orden
    for c in salida.columns.drop("configuracion"):
        salida[c] = pd.to_numeric(salida[c])
    return salida
