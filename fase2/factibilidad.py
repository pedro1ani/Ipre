"""Representatividad de los huecos reales; no genera estimaciones de concentración."""
import hashlib
import itertools
import math
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata

from protocolo.datos import SEMILLA
from .datos import MIN_GRUPOS, MIN_PARES, SALIDA, guardar
from .regresion import ajustar_fdr

MIN_GRUPOS_U = 3
PERMUTACIONES = 9999


@lru_cache(maxsize=250)
def asignaciones(estratos, etiquetas):
    """Reasigna A/B solo entre grupos con el mismo perfil de series, conservando sus tamaños."""
    estratos = np.array(estratos)
    etiquetas = np.array(etiquetas, dtype=bool)
    bloques = [(np.where(estratos == e)[0], int(etiquetas[estratos == e].sum())) for e in np.unique(estratos)]
    total = math.prod(math.comb(len(ix), k) for ix, k in bloques)
    if total < 20:
        return None, "menos_de_20_asignaciones", total
    if total <= PERMUTACIONES+1:
        mascara = np.zeros((total, len(etiquetas)), dtype=bool)
        for i, gr in enumerate(itertools.product(*(itertools.combinations(ix, k) for ix, k in bloques))):
            mascara[i, list(itertools.chain.from_iterable(gr))] = True
        return mascara, "exacta_estratificada", total
    sem = hashlib.sha256(repr((estratos.tolist(), etiquetas.tolist())).encode()).digest()
    rng = np.random.default_rng(SEMILLA+int.from_bytes(sem[:4], "little"))
    mascara = np.zeros((PERMUTACIONES, len(etiquetas)), dtype=bool)
    for ix, k in bloques:
        if k:
            cuales = rng.random((len(mascara), len(ix))).argsort(axis=1)[:, :k]
            mascara[np.arange(len(mascara))[:, None], ix[cuales]] = True
    return mascara, "monte_carlo_estratificado", total


def comparar(datos, es_a, estratos):
    a, b = datos[es_a], datos[~es_a]
    d = dict(n_A=len(a), n_B=len(b), U_A=np.nan, r_biserial=np.nan, p_auto=np.nan, p_estratos=np.nan,
             prueba="sin_ambos_grupos", asignaciones_posibles=0, sorteos=0)
    if not (len(a) and len(b)):
        return d
    res = mannwhitneyu(a, b, alternative="two-sided", method="auto")
    d.update(U_A=res.statistic, r_biserial=2*res.statistic/(len(a)*len(b))-1)
    if min(len(a), len(b)) < MIN_GRUPOS_U:
        d["prueba"] = "menos_de_3_grupos_por_lado"
        return d
    d["p_auto"] = res.pvalue
    m, modo, total = asignaciones(tuple(estratos), tuple(es_a))
    d.update(prueba=modo, asignaciones_posibles=total)
    if m is not None:
        r = rankdata(datos)
        centro = sum(es_a[estratos == e].sum()*r[estratos == e].mean() for e in set(estratos))
        umbral = abs(r[es_a].sum()-centro)
        extremos = (abs(np.einsum("ij,j->i", m, r, optimize=False)-centro) >= umbral-1e-10).sum()
        d.update(p_estratos=extremos/len(m) if modo.startswith("exacta")
                 else (extremos+1)/(len(m)+1), sorteos=len(m))
    return d


def comparar_ausencias(met, prot, meta):
    filas, efectos = [], []
    gr = meta.grupo.astype(str).to_numpy()
    se = meta.serie_familia.astype(str).to_numpy()
    por_grupo = [np.where(gr == g)[0] for g in sorted(set(gr))]
    xx = prot.to_numpy()
    for y in met:
        obs = met[y].notna().to_numpy()
        for j, gene in enumerate(prot):
            x = xx[:, j]
            vs, pertenece, estratos = [], [], []
            mixtos = 0
            for ix in por_grupo:
                ii = ix[np.isfinite(x[ix])]
                if not len(ii):
                    continue
                if obs[ix].any() and not obs[ix].all():
                    mixtos += 1
                    continue
                vs.append(np.median(x[ii]))
                pertenece.append(obs[ix].all())
                estratos.append("|".join(sorted(se[ii])))
            d = comparar(np.array(vs, float), np.array(pertenece, bool), np.array(estratos, dtype=str))
            a, b = x[obs & np.isfinite(x)], x[~obs & np.isfinite(x)]
            filas.append(dict(objetivo=y, proteina=gene, cultivos_A=len(a), cultivos_B=len(b),
                              grupos_mixtos_excluidos=mixtos, **d))
            cuant = {}
            for nombre, v in (("A", a), ("B", b)):
                stat = np.quantile(v, [0, .1, .25, .5, .75, .9, 1]) if len(v) else [np.nan]*7
                cuant.update({nombre+"_"+k: z for k, z in zip(("min", "q10",
                             "q25", "mediana", "q75", "q90", "max"), stat)})
            fuera = central = solap = np.nan
            if len(a) and len(b):
                fuera = np.mean((b < a.min()) | (b > a.max()))
                central = np.mean((b >= cuant["A_q10"]) & (b <= cuant["A_q90"]))
                ancho = max(a.max(), b.max())-min(a.min(), b.min())
                solap = max(0, min(a.max(), b.max())-max(a.min(), b.min()))/ancho if ancho else 1
            efectos.append(dict(objetivo=y, proteina=gene, r_biserial_grupos=d["r_biserial"],
                                fraccion_B_fuera_rango_A=fuera, fraccion_B_en_q10_q90_A=central,
                                solape_longitud_rangos=solap, **cuant))
    mw = pd.DataFrame(filas)
    ajustar_fdr(mw, "p_estratos")
    ajustar_fdr(mw, "p_auto")
    guardar(mw, "mann_whitney_results.csv")
    guardar(pd.DataFrame(efectos), "distribution_effect_sizes.csv")
    return mw


def clasificar(x, dominio, evidencia, prueba, preseleccion):
    n, ng, inferior, q10, q90, superior, distintos = dominio
    if not np.isfinite(x):
        return "No evaluable", "proteina_no_medida"
    if n < MIN_PARES or ng < MIN_GRUPOS or distintos < 2:
        return "No evaluable", "sin_entrenamiento_pareado_suficiente"
    if x < inferior or x > superior:
        return "Riesgosa", "fuera_del_rango_de_otros_grupos"
    if prueba.n_B >= 3 and prueba.n_A >= 3 and abs(prueba.r_biserial) >= .50:
        return "Riesgosa", "desplazamiento_grande_entre_grupos"
    if evidencia["soporte_externo"] == 0:
        return "No evaluable", "sin_predicciones_externas_comparables"
    if x < q10 or x > q90:
        return "Condicionada", "cola_del_entrenamiento"
    if not evidencia["ventaja_reproducida"]:
        return "Condicionada", "ventaja_externa_no_demostrada"
    if not preseleccion:
        return "Condicionada", "relacion_exploratoria_no_preseleccionada"
    if not np.isfinite(prueba.p_estratos) or abs(prueba.r_biserial) >= .30:
        return "Condicionada", "representatividad_incierta"
    return "Favorable", "en_rango_central_con_respaldo_predictivo_y_distribucional"


def factibilidad(met, prot, meta, mw, val, biologia):
    base = val[val.escala.eq("mM")]
    idx = ["objetivo", "proteina"]
    ext = base[base.validacion.eq("perturbacion")].set_index(idx)
    ser = base[base.validacion.eq("serie")].set_index(idx)

    def sustento(t):
        return ((t.n >= MIN_PARES) & (t.grupos >= MIN_GRUPOS) & (t.bloques >= 3) & (t.delta_MAE_mediana < 0) &
                (2*t.bloques_mejora_mediana > t.bloques) & (2*t.grupos_mejora_mediana > t.grupos) &
                (t.n_comunes_KNN >= MIN_PARES) & (t.MAE_en_comunes_KNN < t.MAE_KNN_en_comunes))
    ev = pd.DataFrame({"soporte_externo": np.minimum(ext.n, ser.n),
                       "ventaja_reproducida": sustento(ext) & sustento(ser)})
    info = mw.set_index(idx)
    biol = biologia.set_index(idx)
    seleccion = pd.read_csv(SALIDA/"seleccion_anidada.csv", keep_default_na=False)
    votos = {}
    for r in seleccion[seleccion.fold.str.startswith("E")].itertuples():
        if r.modelo != "mediana":
            for p in r.proteinas.split("|")[:1 if r.modelo == "OLS1" else 3]:
                votos[(r.objetivo, p)] = votos.get((r.objetivo, p), 0)+1
    ev["seleccion_en_5_entrenamientos"] = pd.Series(
        votos, dtype=float).reindex(ev.index).fillna(0).astype(int)
    reg = pd.read_csv(SALIDA/"protein_metabolite_regressions.csv").set_index(idx)
    ranking = (reg[["ambos_medidos", "pendiente", "rho", "p_rho_q_bh"]].join(biol[["clase_biologica"]]).join(ev)
               .join(ext[["n", "grupos", "MAE_mM", "delta_MAE_mediana", "n_comunes_KNN", "MAE_en_comunes_KNN", "MAE_KNN_en_comunes"]])
               .join(ser[["n", "delta_MAE_mediana"]], rsuffix="_serie").reset_index())
    ranking = ranking.sort_values(["objetivo", "ventaja_reproducida", "delta_MAE_mediana", "n", "proteina"],
                                  ascending=[True, False, True, False, True])
    ranking["puesto_exploratorio"] = ranking.groupby("objetivo").cumcount()+1
    guardar(ranking, "protein_predictor_ranking.csv")
    gr = meta.grupo.to_numpy()
    xx = prot.to_numpy()
    registros = []
    for y in met:
        obs = met[y].notna().to_numpy()
        for j, p in enumerate(prot):
            evidencia = ev.loc[y, p].to_dict()
            distrib = info.loc[y, p]
            preseleccion = (biol.at[(y, p), "clase_biologica"] ==
                            "directa" or evidencia["seleccion_en_5_entrenamientos"] >= 3)
            for grupo in np.unique(gr[~obs]):
                mask = obs & (gr != grupo) & np.isfinite(xx[:, j])
                a = xx[mask, j]
                cu = np.quantile(a, [0, .1, .9, 1]) if len(a) else [np.nan]*4
                variacion = min(len(np.unique(a)), met.loc[mask, y].nunique())
                dominio = (len(a), len(set(gr[mask])), *cu, variacion)
                for i in np.where(~obs & (gr == grupo))[0]:
                    v = xx[i, j]
                    categoria, motivo = clasificar(v, dominio, evidencia, distrib, preseleccion)
                    registros.append(dict(cultivo=met.index[i], objetivo=y, proteina=p, grupo=grupo,
                                          abundancia_proteina=v, pares_entrenamiento=dominio[0], grupos_entrenamiento=dominio[1],
                                          minimo=cu[0], q10=cu[1], q90=cu[2], maximo=cu[3], fuera_rango=(
                        v < cu[0] or v > cu[3]) if np.isfinite(v) and len(a) else np.nan,
                        categoria=categoria, motivo=motivo, **evidencia))
    casos = pd.DataFrame(registros)
    guardar(casos, "extrapolation_analysis.csv")
    categorias = ["Favorable", "Condicionada", "Riesgosa", "No evaluable"]
    totales = casos.groupby(["cultivo", "objetivo", "categoria"]).size().unstack(
        fill_value=0).reindex(columns=categorias, fill_value=0)
    totales["categoria"] = [next(c for c in categorias if fila[c] > 0) for _, fila in totales.iterrows()]
    genes = (casos[casos.categoria.eq("Favorable")].groupby(["cultivo", "objetivo"]).proteina.agg("|".join))
    totales["proteinas_favorables"] = genes
    guardar(totales.reset_index(), "imputation_feasibility.csv")
    return totales, ranking
