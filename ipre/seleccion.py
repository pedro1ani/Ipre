"""Elección y calibración interna. No lee resultados ni medidas del bloque externo."""
import math
from itertools import combinations

import numpy as np
import pandas as pd

from .estudio import MEDIANA, OPCIONES, POR_ID, Opcion, ajustar_particion, particiones

TOLERANCIA_MAE = 0.05
PROTOCOLOS = ("original", "menor_mae", "tolerancia_5")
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
    extra = a.notna() & b.isna() & y.notna()
    perdidas = b.notna() & a.isna() & y.notna()
    relativa, caso = cambio_relativo(ea.mean(), eb.mean(), y[ok])
    return dict(n_adicionales=int(extra.sum()), grupos_adicionales=t.loc[extra, "grupo"].nunique(),
                MAE_adicional_mM=(a[extra]-y[extra]).abs().mean(), n_perdidas=int(perdidas.sum()),
                grupos_perdidos=t.loc[perdidas, "grupo"].nunique(),
                MAE_solo_ref_mM=(b[perdidas]-y[perdidas]).abs().mean(),
                delta_MAE_pct=relativa, base_relativa=caso,
                RMSE_alt_mM=np.sqrt(ea.pow(2).mean()), RMSE_ref_mM=np.sqrt(eb.pow(2).mean()),
                n_comunes=int(ok.sum()), grupos_comunes=len(grupos), MAE_alt_mM=ea.mean(),
                MAE_ref_mM=eb.mean(), delta_MAE_mM=d.mean(), delta_grupos=grupos.mean(),
                SE_grupos=grupos.sem(), bloques_mejoran=int((bloques < 0).sum()),
                bloques_comunes=len(bloques), bloques_empeoran=int((bloques > 0).sum()), grupos_mejoran=int((grupos < 0).sum()),
                grupos_empeoran=int((grupos > 0).sum()),
                SD_MAE_grupos_alt_mM=ea.groupby(t.grupo).mean().std(),
                SD_MAE_grupos_ref_mM=eb.groupby(t.grupo).mean().std(),
                sesgo_alt_mM=(a[ok]-y[ok]).mean(),
                sesgo_ref_mM=(b[ok]-y[ok]).mean(), n_alt=int((a.notna() & y.notna()).sum()),
                n_ref=int((b.notna() & y.notna()).sum()))


def cambio_relativo(alt, ref, verdades):
    """El umbral protege la división numérica; no representa un límite instrumental."""
    if not np.isfinite(alt) or not np.isfinite(ref):
        return np.nan, "sin_pares"
    escala = np.median(np.abs(verdades)) if len(verdades) else 0.
    piso = max(1e-12, 100*np.finfo(float).eps*escala)
    if ref <= piso:
        return np.nan, "referencia_cero_o_casi_cero"
    return 100*(alt-ref)/ref, "relativa"


def limite(ref, caso, margen):
    return ref*(1+margen) if caso == "relativa" else ref


def dentro(alt, ref, caso, margen):
    if not np.isfinite(alt) or not np.isfinite(ref):
        return False
    if caso != "relativa":
        return alt <= ref
    return alt <= np.nextafter(limite(ref, caso, margen), np.inf)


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


def seleccionar_tres(base, y, train):
    verdad = observaciones(base, y, train).dropna(subset=["verdad_mM"])
    filas, partes, fichas = [], [], []
    suficientes = verdad.grupo.nunique() >= MIN_GRUPOS and verdad.verdad_mM.nunique() > 1
    if suficientes:
        for i, (tr, te) in enumerate(particiones(train, base.meta.grupo, 3)):
            ajuste = ajustar_particion(base, y, tr, te)
            partes.append(observaciones(base, y, te).assign(bloque=i).join(ajuste.pred))
            fichas.append(ajuste.fichas)
    completas = pd.concat(partes) if partes else observaciones(base, y, train).assign(bloque=-1)
    t = completas.dropna(subset=["verdad_mM"])
    from .matriz import identidad
    traza = base.traza
    huecos = traza.loc[traza.serie_modelo.eq(y) & traza.muestra.isin(train)
                       & traza.estado.eq("not_detected_unspecified"), "muestra"]
    if verdad.empty or identidad(base, y) == "requiere_revision":
        huecos = huecos.iloc[:0]
    h = completas.reindex(huecos)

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
        previo = motivo
        gerosa = parear(t, c, "control:"+c) if op.fuente == "B" else None
        adicional = None
        if op.panel in BASE_PANEL:
            control = Opcion(op.fuente, BASE_PANEL[op.panel], op.p-1, op.metodo, op.k).id
            adicional = parear(t, c, control)
        if motivo == "admisible" and gerosa is not None and not ventaja(gerosa, minimo=10):
            motivo = "sin_ventaja_pareada_por_agregar_MMC2_al_mismo_panel"
        elif motivo == "admisible" and adicional is not None and not ventaja(adicional):
            motivo = "sin_ventaja_estable_al_agregar_familia"
        original = ("sin_ventaja_estable_frente_a_mediana"
                    if previo == "admisible" and op.p and not ventaja(m) else motivo)
        filas.append(dict(motivo_base=motivo, motivo_original=original, MAE_mM=err.mean(),
                          pasa_soporte=bool(suficientes and n),
                          pasa_calibracion=bool(np.isfinite(radio) and np.isfinite(cob)) if n else np.nan,
                          pasa_cobertura=(n/total >= (MIN_COBERTURA if op.p else .5)) if total and n else np.nan,
                          pasa_radio=bool(iqr > 0 and radio <= 2*iqr) if np.isfinite(radio) else np.nan,
                          pasa_intervalo=cob >= NOMINAL if np.isfinite(cob) else np.nan,
                          pasa_mediana_original=ventaja(m) if op.p and m["n_comunes"] else np.nan,
                          pasa_fuente=ventaja(gerosa,10) if gerosa and gerosa["n_comunes"] else np.nan,
                          pasa_familia=ventaja(adicional) if adicional and adicional["n_comunes"] else np.nan,
                          RMSE_mM=np.sqrt(err.pow(2).mean()), sesgo_mM=(pred-t.loc[pred.index, "verdad_mM"]).mean(),
                          SD_MAE_grupos_mM=err.groupby(gr).mean().std(),
                          amplitud_media_mM=(pred+radio-(pred-radio).clip(lower=0)).mean(),
                          huecos_train=len(h), huecos_con_respuesta=int(serie(h, c).notna().sum()),
                          id=c, fuente=op.fuente, panel=op.panel, metodo=op.metodo, p=op.p,
                          k=op.k, n=n, intentos=total, grupos=gr.nunique(),
                          cobertura=n/total if total else np.nan, radio90_mM=radio,
                          cobertura_intervalo_interna_por_exclusion=cob, IQR_train_mM=iqr,
                          MAE_grupos_mM=err.groupby(gr).mean().mean(),
                          estabilidad_atributos=estabilidad(fichas, c), motivo=motivo,
                          delta_mediana_pareado_mM=m["delta_grupos"]))
    admisibles = [r for r in filas if r["motivo_original"] == "admisible"]
    especificas = [r for r in admisibles if r["p"]]
    plan = ordenar(t, especificas)[:1]
    if plan:
        libres = serie(t, plan[0]["id"]).isna()
        alternativas = [r for r in especificas if (libres & serie(t, r["id"]).notna()).any()]
        plan.extend(ordenar(t, alternativas)[:1])
    controles = [r for r in admisibles if not r["p"]]
    if controles:
        plan.extend(ordenar(t, controles)[:1])
    planes = {"original": plan}
    elegibles = [r for r in filas if r["motivo_base"] == "admisible"]
    referencia = comparar_admisibles(t, elegibles)
    for nombre, margen in [("menor_mae", 0.), ("tolerancia_5", TOLERANCIA_MAE)]:
        planes[nombre] = elegir_jerarquia(t, h, elegibles, referencia, margen)
    for r in filas:
        for nombre, plan in planes.items():
            r["orden_"+nombre] = next((i for i, a in enumerate(plan, 1) if a["id"] == r["id"]), None)
        r["motivo"] = (r["motivo_base"] if r["motivo_base"] != "admisible" else
                       r.get("motivo_banda", "sin_soporte_comparable"))
        if r["orden_tolerancia_5"]:
            r["motivo"] = "seleccionada"
        elif r.get("cumple_5", False):
            r["motivo"] = "dentro_del_margen_sin_ventaja_de_cobertura_o_prioridad"
    return planes, pd.DataFrame(filas).reindex(columns=list(dict.fromkeys(
        [k for r in filas for k in r] + COLUMNAS_BANDA))), t


def seleccionar(base, y, train):
    planes, reglas, t = seleccionar_tres(base, y, train)
    return planes["tolerancia_5"], reglas, t


COLUMNAS_BANDA = ["referencia", "n_nucleo", "grupos_nucleo", "MAE_nucleo_mM",
                  "MAE_ref_pareado_mM", "MAE_alt_pareado_mM", "limite_5_mM", "delta_pct",
                  "pares_ref", "grupos_ref", "cumple_5", "cumple_0", "caso_relativo",
                  "n_extra_ref", "MAE_extra_ref_mM", "motivo_banda"]


def comparar_admisibles(t, filas):
    """Una base común para elegir la referencia y una comparación pareada para cada alternativa."""
    if not filas:
        return None
    nucleo = t.index
    comparables = []
    for r in sorted(filas, key=lambda f: (-f["n"], f["id"])):
        posibles = nucleo.intersection(serie(t, r["id"]).dropna().index)
        if t.loc[posibles, "grupo"].nunique() >= MIN_GRUPOS and t.loc[posibles, "bloque"].nunique() >= 2:
            nucleo = posibles
            comparables.append(r)
        else:
            r.update(motivo_banda="sin_nucleo_comun_suficiente", cumple_5=False, cumple_0=False)
    if not comparables:
        return None
    verdad = t.loc[nucleo, "verdad_mM"]
    for r in comparables:
        r["MAE_nucleo_mM"] = (t.loc[nucleo, r["id"]]-verdad).abs().mean()
    ref = min(comparables, key=lambda r: (r["MAE_nucleo_mM"], -r["n"], r["radio90_mM"], r["p"], r["id"]))
    ref_core = ref["MAE_nucleo_mM"]
    _, caso_core = cambio_relativo(ref_core, ref_core, verdad)
    for r in comparables:
        d = parear(t, r["id"], ref["id"])
        def pasa(margen):
            return (dentro(r["MAE_nucleo_mM"], ref_core, caso_core, margen)
                    and dentro(d["MAE_alt_mM"], d["MAE_ref_mM"], d["base_relativa"], margen))
        ok = pasa(TOLERANCIA_MAE)
        r.update(referencia=ref["id"], n_nucleo=len(nucleo), grupos_nucleo=t.loc[nucleo,"grupo"].nunique(),
                 limite_nucleo_5=limite(ref_core, caso_core, TOLERANCIA_MAE),
                 MAE_ref_pareado_mM=d["MAE_ref_mM"], MAE_alt_pareado_mM=d["MAE_alt_mM"],
                 limite_5_mM=limite(d["MAE_ref_mM"], d["base_relativa"], TOLERANCIA_MAE),
                 delta_pct=d["delta_MAE_pct"], pares_ref=d["n_comunes"], grupos_ref=d["grupos_comunes"],
                 cumple_5=ok, cumple_0=pasa(0.), caso_relativo=d["base_relativa"],
                 n_extra_ref=d["n_adicionales"], MAE_extra_ref_mM=d["MAE_adicional_mM"],
                 motivo_banda="dentro_del_margen" if ok else "excede_el_margen_pareado")
    return ref


def elegir_jerarquia(t, h, filas, ref, margen):
    """Compara los planes completos en las mismas celdas de su referencia."""
    if ref is None:
        return []
    aptas = [r for r in filas if r.get("cumple_5" if margen else "cumple_0", False)]
    reales = {r["id"]: serie(h, r["id"]).notna().to_numpy() for r in aptas}
    pred = {r["id"]: t[r["id"]].to_numpy() for r in aptas}
    y = t.verdad_mM.to_numpy()
    base = pred[ref["id"]]
    especificas = [r for r in aptas if r["p"]]
    medianas = [r for r in aptas if not r["p"]]
    mejor, clave_mejor = [], None

    def probar(plan):
        nonlocal mejor, clave_mejor
        if not margen and plan[0]["id"] != ref["id"]:
            return
        v = np.full(len(t), np.nan)
        hs = np.zeros(len(h), bool)
        ht = hs.copy()
        vs = np.zeros(len(t), bool)
        radios = np.full(len(t), np.nan)
        for i, r in enumerate(plan):
            c = r["id"]
            nuevas = np.isnan(v) & np.isfinite(pred[c])
            if i and not nuevas.any():
                return  # No hay un error interno con el que evaluar este respaldo.
            v[nuevas] = pred[c][nuevas]
            radios[nuevas] = r["radio90_mM"]
            if r["p"]:
                hs |= reales[c] & ~ht
                vs |= nuevas
            ht |= reales[c]
        par = np.isfinite(v) & np.isfinite(base)
        error = np.abs(v[par]-y[par]).mean()
        ref_error = np.abs(base[par]-y[par]).mean()
        _, caso = cambio_relativo(error, ref_error, y[par])
        if not dentro(error, ref_error, caso, margen):
            return
        primero = plan[0]
        # Los empates de precisión entre planes se juzgan en el núcleo idéntico.
        # Las medianas pueden completar huecos, pero no aumentan hs ni vs.
        clave = (-int(hs.sum()), -int(ht.sum()), -int(vs.sum()), -int(np.isfinite(v).sum()),
                 primero["MAE_nucleo_mM"], np.nanmean(radios), primero["SD_MAE_grupos_mM"],
                 -np.nan_to_num(primero["estabilidad_atributos"]), len(plan),
                 sum(r["p"] for r in plan), tuple(r["id"] for r in plan))
        if clave_mejor is None or clave < clave_mejor:
            mejor, clave_mejor = plan, clave

    for r in aptas:
        if not margen and r["id"] != ref["id"]:
            continue
        probar([r])
        if r["p"]:
            for m in medianas:
                probar([r, m])
            for otra in especificas:
                if otra is r or not (np.isnan(pred[r["id"]]) & np.isfinite(pred[otra["id"]])).any():
                    continue
                probar([r, otra])
                for m in medianas:
                    probar([r, otra, m])
    return mejor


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


def contrastar_jerarquia(plan, tabla, referencia):
    """Cuenta y compara las respuestas de los respaldos sin usar mediciones externas."""
    if not plan or referencia not in tabla:
        return {}
    pred = pd.Series(np.nan, index=tabla.index)
    for r in plan:
        pred = pred.fillna(serie(tabla, r["id"]))
    return parear(tabla.assign(jerarquia=pred), "jerarquia", referencia)


def tras_reajuste(planes, ajuste, tabla, reglas, *, externa=False):
    ref = next(iter(reglas.referencia.dropna()), None)
    salida = {}
    for nombre, plan in planes.items():
        if nombre == "original" and externa:
            salida[nombre] = plan  # El control conserva el orden y los saltos del código original.
            continue
        apto = [r for r in plan if r["id"] in ajuste.pred.columns]
        # Si falla un ajuste, retirar una rama cambia la mezcla de errores.
        if nombre != "original" and apto and len(apto) != len(plan):
            par = contrastar_jerarquia(apto, tabla, ref)
            margen = TOLERANCIA_MAE if nombre == "tolerancia_5" else 0.
            if not par or par["grupos_comunes"] < MIN_GRUPOS or not dentro(
                par["MAE_alt_mM"], par["MAE_ref_mM"], par["base_relativa"], margen
            ):
                apto = []
        salida[nombre] = apto
    return salida
