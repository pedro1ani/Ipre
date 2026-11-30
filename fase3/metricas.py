"""La comparación de errores conserva las mismas máscaras y da un voto a cada cultivo y objetivo."""
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, norm

from protocolo.datos import SEMILLA
from .diseno import BASE, CLAVES, KNN_BASE, MODELOS, SALIDA, SENS, guardar
from .modelos import MOTIVOS
from .regla import aplicar_reglas, leer

FINAL = "Regla/final"
CONTROL = "Control/regla_665e4ac"
ORIGINAL = "Referencia/regla_original"
FACT = norm.ppf(.95)


def nombre_prueba(fold, tipo):
    if tipo == "individual":
        return "perturbacion" if fold.startswith("E") else "serie"
    return "patrones" if fold.startswith("E") else "serie_con_patrones"


def externas(reglas, folds, original, aportes):
    partes = []
    for fold in folds:
        q, pr, mot, sd = leer(fold)
        sub = reglas[reglas.fold.eq(fold)]
        perfil = sub.set_index(["objetivo", "perfil", "clave"]).radio90
        q["prueba"] = [nombre_prueba(fold, t) for t in q.tipo]
        for j, clave in enumerate(CLAVES):
            y = q.objetivo.to_numpy()
            inds = pd.MultiIndex.from_arrays([y, q.perfil, np.repeat(clave, len(q))])
            glob = pd.MultiIndex.from_arrays([y, np.repeat("todos", len(q)), np.repeat(clave, len(q))])
            r = perfil.reindex(inds).to_numpy()
            r = np.where(np.isfinite(r), r, perfil.reindex(glob))
            p = pr[:, j]
            partes.append(q.assign(clave=clave, pred=p, motivo=np.array(MOTIVOS)[mot[:, j]], sd=sd[:, j],
                                   lo90=np.maximum(0, p-r), hi90=p+r))
        for nombre, filtros in [(CONTROL, None), (FINAL, aportes[aportes.fold.eq(fold)])]:
            selected = aplicar_reglas(q, pr, mot, sd, sub, aportes=filtros)
            selected["metodo_elegido"] = selected.clave
            selected["clave"] = nombre
            partes.append(selected)
        ref = original[original.fold.eq(fold)].set_index("evento").loc[q.evento]
        assert np.array_equal(q.objetivo, ref.objetivo) and np.allclose(q.verdad, ref.verdad)
        partes.append(q.assign(clave=ORIGINAL, pred=ref.pred.to_numpy(), motivo=ref.motivo.to_numpy(),
                               metodo_elegido=ref.clave.to_numpy(), sd=np.nan, lo90=np.nan, hi90=np.nan))
    t = pd.concat(partes, ignore_index=True)
    t["lo90_bayes"] = np.maximum(0, t.pred-FACT*t.sd)
    t["hi90_bayes"] = t.pred+FACT*t.sd
    assert not t.duplicated(["fold", "evento", "clave"]).any()
    guardar(t, "external_predictions.csv.gz")
    return t


def metricas(t):
    z = t.copy()
    z["err"] = z.pred-z.verdad
    z["absoluto"] = z.err.abs()
    z["cuadrado"] = z.err**2
    z["sobre_IQR"] = z.absoluto/z.IQR_train.where(z.IQR_train > 0)
    for tipo, cols in [("emp", ("lo90", "hi90")), ("bay", ("lo90_bayes", "hi90_bayes"))]:
        lo, hi = (z[c] for c in cols)
        z["acierto_"+tipo] = np.where(lo.notna() & hi.notna(), z.verdad.between(lo, hi), np.nan)
        z["ancho_"+tipo] = hi-lo
    keys = ["prueba", "clave"]
    cols = ["err", "absoluto", "cuadrado", "sobre_IQR",
            "acierto_emp", "ancho_emp", "acierto_bay", "ancho_bay", "sd"]
    cel = z.groupby(keys+["cultivo", "objetivo", "grupo"], sort=False, as_index=False)[cols].mean()
    tablas = []
    for k in [keys+["objetivo"], keys]:
        ev = z.groupby(k, sort=False)
        c = cel.groupby(k, sort=False)
        r = pd.DataFrame({"eventos": ev.size(), "predicciones": ev.pred.count(), "intentos_celdas": c.size(),
                          "celdas_con_pred": c.absoluto.count(), "grupos_con_pred": cel[cel.absoluto.notna()].groupby(k).grupo.nunique(),
                          "MAE_mM": c.absoluto.mean(), "RMSE_mM": np.sqrt(c.cuadrado.mean()), "sesgo_mM": c.err.mean(),
                          "MAE_sobre_IQR": c.sobre_IQR.mean(), "celdas_con_IQR": c.sobre_IQR.count(),
                         "SD_MAE_entre_grupos": cel.groupby(k+["grupo"]).absoluto.mean().groupby(level=k).std(),
                          "intervalos90": ev.acierto_emp.count(), "cobertura_empirica90": c.acierto_emp.mean(),
                          "amplitud90_mM": c.ancho_emp.mean(), "sd_predictiva_media_mM": c.sd.mean(),
                          "intervalos90_bayes": ev.acierto_bay.count(), "cobertura90_bayes": c.acierto_bay.mean(),
                          "amplitud90_bayes_mM": c.ancho_bay.mean()})
        r["cobertura_eventos"] = r.predicciones/r.eventos
        r["abstencion_eventos"] = 1-r.cobertura_eventos
        r["cobertura_celdas"] = r.celdas_con_pred/r.intentos_celdas
        r["disponibilidad_intervalo90"] = r.intervalos90/r.eventos
        tablas.append(r.reset_index())
    por, globales = tablas
    macro = por.groupby(keys).agg(MAE_macro_mM=("MAE_mM", "mean"), objetivos_evaluados=("MAE_mM", "count"))
    globales = globales.merge(macro, on=keys)
    guardar(por, "final_metabolite_metrics.csv")
    guardar(globales, "final_model_comparison.csv")
    return globales, por


@lru_cache(maxsize=64)
def sorteos(n):
    rng = np.random.default_rng(SEMILLA+n)
    if n <= 12:
        signs = 2*((np.arange(2**n)[:, None] >> np.arange(n)) & 1)-1
    else:
        signs = rng.choice([-1., 1.], size=(4095, n))
    boot = rng.integers(n, size=(2000, n))
    return signs.astype(float), boot


def prueba_pareada(vector):
    d = np.asarray(vector, float)
    n = len(d)
    if n < 5:
        return np.nan, np.nan, np.nan
    signs, boot = sorteos(n)
    obs = abs(d.mean())
    extremos = (abs(np.einsum("ij,j->i", signs, d)/n) >= obs-1e-12).sum()
    p = extremos/len(signs) if n <= 12 else (extremos+1)/(len(signs)+1)
    lo, hi = np.quantile(d[boot].mean(axis=1), [.025, .975])
    return p, lo, hi


def contrastes(t):
    diseno = [("seleccion_met", "M1", "M0"), ("seleccion_prot", "M3", "M2"), ("agregar_prot_sin_filtro", "M4", "M0"),
              ("agregar_prot_seleccion", "M5", "M1"), ("seleccion_mixta",
                                                       "M5", "M4"), ("filtro_dominio", "M6", "M5"),
              ("solo_proteinas_vs_solo_met", "M3", "M1")]
    pares = [(nombre, a+"/"+m, b+"/"+m) for nombre, a, b in diseno for m in MODELOS]
    pares += [("balance_KNN", c+"/KNN3", c+"/KNN3_sin_balance") for c in ("M4", "M5")]
    pares += [("estimar_proteinas", SENS, "M5/Bayes"), ("regla_vs_original", FINAL, ORIGINAL),
              ("regla_vs_KNN", FINAL, KNN_BASE), ("regla_vs_mediana", FINAL, BASE)]
    pares += [("frente_al_control_KNN", c, KNN_BASE) for c in CLAVES if c not in (KNN_BASE, SENS)]
    todo, por_obj = [], []
    for prueba, pr in t.groupby("prueba"):
        keys = ["fold", "evento", "cultivo", "objetivo", "grupo"]
        wide = pr.assign(abs_e=(pr.pred-pr.verdad).abs()).pivot(index=keys, columns="clave", values="abs_e")
        for nombre, a, b in pares:
            z = wide[[a, b]].copy().dropna()
            x = z.reset_index().groupby(["cultivo", "objetivo", "grupo"],
                                        sort=False)[[a, b]].mean().reset_index()

            def fila(c, objetivo="todos"):
                d = c[a]-c[b]
                g = d.groupby(c.grupo).mean()
                p, li, ls = prueba_pareada(g)
                return dict(prueba=prueba, contraste=nombre, modelo=a, referencia=b, objetivo=objetivo,
                            celdas_comunes=len(c), grupos=len(g), MAE_modelo_mM=c[a].mean(), MAE_ref_mM=c[b].mean(),
                            delta_micro_mM=d.mean(), delta_grupos_mM=g.mean(), IC95_grupos_inf=li, IC95_grupos_sup=ls,
                            p_cambio_signo=p)
            r = fila(x)
            r.update(eventos_comunes=len(z), solo_modelo=int((wide[a].notna() & wide[b].isna()).sum()),
                     solo_referencia=int((wide[b].notna() & wide[a].isna()).sum()))
            todo.append(r)
            if nombre in ("agregar_prot_seleccion", "regla_vs_KNN", "regla_vs_original", "estimar_proteinas"):
                por_obj.extend(fila(c, y) for y, c in x.groupby("objetivo", sort=False))
    for arr, archivo in [(todo, "ablation_paired.csv"), (por_obj, "ablation_by_metabolite.csv")]:
        z = pd.DataFrame(arr)
        z["q_BH"] = np.nan
        # Una familia por prueba y por alcance (global o exploración de objetivos).
        for _, ix in z[z.p_cambio_signo.notna()].groupby("prueba").groups.items():
            z.loc[ix, "q_BH"] = false_discovery_control(z.loc[ix, "p_cambio_signo"].to_numpy())
        guardar(z, archivo)
