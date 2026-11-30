"""Aprende alternativas en los tres bloques internos; aplicar una regla no consulta la verdad."""
import math

import numpy as np
import pandas as pd

from .diseno import BASE, CLAVES, KNN_BASE, MIN_G, MIN_N, NIVEL, REFERENCIAS, SALIDA
from .modelos import MOTIVOS

PRODUCCION = [KNN_BASE, *[c for c in CLAVES if c.startswith(("M0/", "M1/", "M6/")) and c != KNN_BASE], BASE]


def leer(fold, real=False):
    carpeta = SALIDA/("aplicacion" if real else "particiones")/fold
    q = pd.read_csv(carpeta/"consultas.csv.gz", float_precision="round_trip")
    with np.load(carpeta/"pred.npz", allow_pickle=False) as z:
        assert list(z["claves"]) == CLAVES and len(z["pred"]) == len(q)
        return q, z["pred"], z["motivo"], z["sd"]


def radio(errores, grupos):
    """Un máximo de error por perturbación. Con menos de nueve grupos no hay radio al 90 %."""
    ids = np.unique(grupos)
    k = math.ceil(NIVEL*(len(ids)+1))
    if k > len(ids) or not len(ids):
        return np.nan
    return float(np.sort([np.max(errores[grupos == g]) for g in ids])[k-1])


def evidencia(errores, grupos, cultivos, bloques):
    """Los dos métodos se comparan en iguales eventos y cada cultivo tiene un único voto."""
    u, inv = np.unique(cultivos, return_inverse=True)
    d = np.bincount(inv, weights=errores)/np.bincount(inv)
    primero = np.unique(inv, return_index=True)[1]
    gs, fs = grupos[primero], bloques[primero]
    dg = np.array([d[gs == i].mean() for i in np.unique(gs)])
    db = np.array([d[fs == i].mean() for i in np.unique(fs)])
    se = dg.std(ddof=1)/np.sqrt(len(dg)) if len(dg) > 1 else np.inf
    return len(u), len(dg), len(db), int((db < 0).sum()), dg.mean(), se


def aprender(fold):
    partes = [leer(f"{fold}_i{i}") for i in range(3)]
    meta = pd.concat([t[0] for t in partes], ignore_index=True)
    pred = np.vstack([t[1] for t in partes])
    resultados = []
    for y, iy in meta.groupby("objetivo", sort=False).indices.items():
        sub = meta.iloc[iy]
        perfiles = {"todos": iy}
        perfiles.update({k: iy[i] for k, i in sub.groupby("perfil", sort=False).indices.items()
                         if sub.iloc[i].cultivo.nunique() >= MIN_N})
        for perfil, idx in perfiles.items():
            z = meta.iloc[idx]
            yg = z.verdad.to_numpy()
            gr = z.grupo.to_numpy()
            cu = z.cultivo.to_numpy()
            bl = z.fold.to_numpy()
            nref = len(set(cu[np.isfinite(pred[idx, 0])]))
            for j, c in enumerate(CLAVES):
                errores = np.abs(pred[idx, j]-yg)
                ok = np.isfinite(errores)
                n = len(set(cu[ok]))
                ng = len(set(gr[ok]))
                nb = len(set(bl[ok]))
                rad = radio(errores[ok], gr[ok]) if ok.any() else np.nan
                # Un radio por modelo también permite evaluar calibración en las ablaciones no desplegadas.
                iqr = z.IQR_train.to_numpy()
                es = ok & (iqr > 0)
                scaled = np.median(errores[es]/iqr[es]) if es.any() else np.nan
                valida = False
                mae = np.nan
                nc = gc = ganados = 0
                dif = se = np.nan
                if c not in PRODUCCION:
                    razon = "solo_comparacion_experimental"
                elif n < MIN_N or ng < MIN_G or nb < 2:
                    razon = "insuficientes_cultivos_grupos_o_bloques"
                elif not np.isfinite(rad):
                    razon = "menos_de_9_grupos_para_intervalo"
                elif c == BASE:
                    valida = bool(np.isfinite(scaled) and scaled <= 1)
                    razon = "sustitucion_general_validada" if valida else "error_relativo_al_IQR_excesivo"
                    mae = evidencia(errores[ok], gr[ok], cu[ok], bl[ok])[4]
                elif n < .70*nref:
                    razon = "cobertura_menor_al_70pct_de_mediana"
                else:
                    controles = [BASE]
                    if c != KNN_BASE:
                        controles.append(KNN_BASE)
                    if c.startswith("M6/"):
                        controles.append("M1/"+c.split("/")[1])
                    controles = list(dict.fromkeys(controles))
                    indices = [CLAVES.index(k) for k in controles]
                    comun = ok & np.isfinite(pred[np.ix_(idx, indices)]).all(axis=1)
                    if comun.any():
                        ev = [evidencia(errores[comun]-np.abs(pred[idx[comun], k]-yg[comun]),
                                        gr[comun], cu[comun], bl[comun]) for k in indices]
                        nc, gc, _, ganados, dif, se = max(ev, key=lambda v: v[4]+v[5])
                        valida = all(a >= MIN_N and b >= MIN_G and e >= 2 and h >= 2 and d < -s-1e-12
                                     for a, b, e, h, d, s in ev)
                        mae = evidencia(errores[comun], gr[comun], cu[comun], bl[comun])[4]
                    razon = "ventaja_pareada_en_entrenamiento" if valida else "ventaja_pareada_no_demostrada"
                resultados.append(dict(fold=fold, objetivo=y, perfil=perfil, clave=c, habilitada=valida,
                                       motivo=razon, n_cultivos=n, n_grupos=ng, n_bloques=nb, n_comunes=nc, grupos_comunes=gc,
                                       bloques_mejora=ganados, delta_medio_grupos_mM=dif, SE_delta=se, MAE_interno_mM=mae,
                                       mediana_error_sobre_IQR=scaled, radio90=rad))
    t = pd.DataFrame(resultados)
    t["orden"] = 0
    for ids in t[t.habilitada].groupby(["objetivo", "perfil"]).groups.values():
        # Orden por error en el MISMO conjunto interno cuando hay varios finalistas con soporte.
        rows = t.loc[ids]
        y, perfil = rows.iloc[0][["objetivo", "perfil"]]
        select = meta.objetivo.eq(y)
        if perfil != "todos":
            select &= meta.perfil.eq(perfil)
        ix = np.flatnonzero(select)
        alts = rows[rows.clave.ne(BASE)]
        while len(alts) > 1:
            jj = [CLAVES.index(k) for k in alts.clave]
            ok = np.isfinite(pred[np.ix_(ix, jj)]).all(axis=1)
            if meta.iloc[ix[ok]].cultivo.nunique() >= MIN_N and meta.iloc[ix[ok]].grupo.nunique() >= MIN_G:
                break
            alts = alts.sort_values(["n_cultivos", "clave"], ascending=[False, True]).iloc[:-1]
        order = list(alts.index)
        if len(order) > 1:
            a = meta.iloc[ix[ok]]

            def error(i):
                k = CLAVES.index(t.at[i, "clave"])
                e = np.abs(pred[ix[ok], k]-a.verdad.to_numpy())
                return evidencia(e, a.grupo.to_numpy(), a.cultivo.to_numpy(), a.fold.to_numpy())[4]
            order = sorted(order, key=lambda i: (error(i), t.at[i, "clave"]))
        for i in set(alts.index).symmetric_difference(rows[rows.clave.ne(BASE)].index):
            t.loc[i, ["habilitada", "motivo"]] = [False, "sin_interseccion_entre_finalistas"]
        order += rows[rows.clave.eq(BASE)].index.tolist()
        t.loc[order, "orden"] = np.arange(1, len(order)+1)
    return t


def aplicar_reglas(q, p, rr, sd, reglas, ausencias=None, aportes=None):
    filtros = {} if aportes is None else {
        (r.objetivo, r.perfil, r.clave, r.caso): r for r in aportes.itertuples()}
    candidatas = reglas[reglas.habilitada].copy()
    candidatas["solo_extension"] = False
    if aportes is not None:
        # Una referencia que nunca puede responder no tiene errores con que comparar.
        # Esta vía necesita evidencia propia contra la mediana y solo se usa sin el KNN fijo.
        ext = aportes[aportes.habilitada & aportes.caso.eq("extension")].copy()
        llaves = ["objetivo", "perfil", "clave"]
        ext = ext.merge(candidatas[llaves], on=llaves, how="left", indicator=True)
        ext = ext[ext["_merge"].eq("left_only")]
        ext["solo_extension"] = True
        preferencia = {c: n for n, c in enumerate(REFERENCIAS)}
        ext["orden"] = 100 + ext.clave.map(preferencia)
        candidatas.loc[candidatas.clave.eq(BASE), "orden"] = 1000
        candidatas = pd.concat([candidatas, ext], ignore_index=True)
    planes = {k: z.sort_values("orden") for k, z in candidatas.groupby(["objetivo", "perfil"])}
    filas = []
    for i, r in enumerate(q.itertuples(index=False)):
        eleccion = ""
        estado = "abstencion"
        motivo = "sin_metodo_validado"
        valor = lo = hi = ds = np.nan
        detalle = []
        perfil_elegido = ""
        caso_elegido = referencia_elegida = ""
        origen = ausencias.at[r.cultivo, r.objetivo] if ausencias is not None else "enmascarada"
        if origen in ("enmascarada", "not_detected_unspecified"):
            vistos = set()
            for perfil in (r.perfil, "todos"):
                opciones = planes.get((r.objetivo, perfil))
                if opciones is None:
                    continue
                for alt in opciones.itertuples():
                    clave = alt.clave
                    firma = (clave, alt.radio90, perfil if aportes is not None else "")
                    if firma in vistos:
                        continue
                    vistos.add(firma)
                    j = CLAVES.index(clave)
                    rad = alt.radio90
                    caso = ref = ""
                    if aportes is not None and clave in REFERENCIAS and np.isfinite(p[i, j]):
                        ref = REFERENCIAS[clave]
                        caso = "comun" if np.isfinite(p[i, CLAVES.index(ref)]) else "extension"
                        if alt.solo_extension and (caso != "extension" or
                                (clave != KNN_BASE and np.isfinite(p[i, CLAVES.index(KNN_BASE)]))):
                            continue
                        prueba = filtros.get((r.objetivo, perfil, clave, caso))
                        if prueba is None or not prueba.habilitada:
                            motivo = "aporte_" + caso + ":" + (prueba.motivo if prueba else "sin_evidencia")
                            detalle.append(clave + ":" + motivo)
                            continue
                        rad = max(rad, prueba.radio90)
                    if not np.isfinite(p[i, j]):
                        motivo = MOTIVOS[rr[i, j]]
                    elif not (np.isfinite(r.IQR_train) and r.IQR_train > 0 and np.isfinite(rad)
                              and rad <= 2*r.IQR_train):
                        motivo = "incertidumbre_supera_2_IQR_o_escala_indefinida"
                    else:
                        eleccion, valor, ds = clave, p[i, j], sd[i, j]
                        lo, hi = max(0, valor-rad), valor+rad
                        perfil_elegido = perfil
                        caso_elegido, referencia_elegida = caso, ref
                        estado = "sustitucion_general" if clave == BASE else "estimacion_con_soporte"
                        motivo = "extension_validada_frente_a_mediana" if alt.solo_extension else alt.motivo
                        break
                    detalle.append(clave+":"+motivo)
                if eleccion:
                    break
        else:
            motivo = "ausencia_no_autorizada"
        filas.append((eleccion, estado, motivo, ";".join(detalle),
                     perfil_elegido, valor, ds, lo, hi, origen, caso_elegido, referencia_elegida))
    ret = pd.DataFrame(filas, columns=["clave", "estado", "motivo", "alternativas_rechazadas", "perfil_regla",
                                       "pred", "sd", "lo90", "hi90", "ausencia_original", "caso_aporte", "referencia_aporte"])
    return pd.concat([q.reset_index(drop=True), ret], axis=1)
