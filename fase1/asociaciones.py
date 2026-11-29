"""Asociación descriptiva por pareja y prueba bilateral por permutaciones de grupos compatibles."""
import hashlib
import itertools
import math
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata, spearmanr

from protocolo.datos import PRIV, PUB, SEMILLA, leer_matriz
from protocolo.diseno import elegibilidad

SALIDA = PRIV / "fase1"
MIN_PARES = 5
PERMUTACIONES = 9999


def rho(x, y):
    if len(x) < MIN_PARES or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan
    return float(spearmanr(x, y).statistic)


@lru_cache(maxsize=40)
def permutaciones(grupos, series, semilla=SEMILLA):
    """Cada bloque de una perturbación se mueve entero a otro con idénticas series y tamaños."""
    n = len(grupos)
    estratos = {}
    for grupo in sorted(set(grupos)):
        filas = sorted((i for i, g in enumerate(grupos) if g == grupo), key=lambda i: (series[i], i))
        firma = tuple(series[i] for i in filas)
        estratos.setdefault(firma, []).append(filas)
    bloques = [np.array(b) for b in estratos.values() if len(b) > 1]
    total = math.prod(math.factorial(len(b)) for b in bloques)
    if total < 20:
        return None, total, "intercambios_insuficientes"
    exacto = total <= PERMUTACIONES + 1
    rep = total if exacto else PERMUTACIONES
    perm = np.tile(np.arange(n, dtype=np.int16), (rep, 1))
    if exacto:
        opciones = [itertools.permutations(range(len(b))) for b in bloques]
        for i, ordenes in enumerate(itertools.product(*opciones)):
            for b, orden in zip(bloques, ordenes):
                perm[i, b.ravel()] = b[list(orden)].ravel()
    else:
        # Misma máscara de pares, mismos sorteos. Independiente del orden de recorrido.
        clave = repr((grupos, series)).encode()
        rng = np.random.default_rng(semilla + int.from_bytes(hashlib.sha256(clave).digest()[:4], "big"))
        for b in bloques:
            orden = rng.random((rep, len(b))).argsort(axis=1)
            perm[:, b.ravel()] = b[orden].reshape(rep, -1)
    return perm, total, "exacta" if exacto else "monte_carlo"


def analizar_par(a, b, grupos, serie, inferencia):
    ok = a.notna() & b.notna()
    x, y = a[ok].to_numpy(), b[ok].to_numpy()
    g = grupos.loc[ok].astype(str).to_numpy()
    obs = rho(x, y)
    n, ng = len(x), len(set(g))
    motivo = ("pares_insuficientes" if n < MIN_PARES else
              "variable_constante" if not np.isfinite(obs) else "estimable")
    r = dict(n=n, grupos=ng, rho=obs, estado=motivo, p=np.nan, tipo_p="sin_prueba",
             perm_admisibles="0", sorteos=0, omisiones_validas=0, rho_min=np.nan,
             rho_max=np.nan, signo_estable=np.nan)
    if motivo != "estimable":
        return r
    # Recalcular rangos después de excluir cada grupo, también en presencia de empates.
    jack = []
    for k in set(g):
        keep = g != k
        if keep.sum() >= MIN_PARES and np.ptp(x[keep]) > 0 and np.ptp(y[keep]) > 0:
            xx, yy = rankdata(x[keep]), rankdata(y[keep])
            xx -= xx.mean()
            yy -= yy.mean()
            jack.append((xx @ yy) / (np.linalg.norm(xx) * np.linalg.norm(yy)))
    if jack:
        r.update(omisiones_validas=len(jack), rho_min=min(jack), rho_max=max(jack),
                 signo_estable=np.mean(np.sign(jack) == np.sign(obs)) if abs(obs)>1e-12 else np.nan)
    if not inferencia:
        r["tipo_p"] = "sin_intercambiabilidad_documentada"
        return r
    if ng < 5:
        r["tipo_p"] = "menos_de_5_grupos"
        return r
    idx, total, modo = permutaciones(tuple(g), tuple(serie.loc[ok].astype(str)))
    r.update(perm_admisibles=str(total), tipo_p=modo)
    if idx is not None:
        xx, yy = rankdata(x), rankdata(y)
        xx -= xx.mean()
        yy -= yy.mean()
        limite = abs(xx @ yy)
        scores = np.einsum("ij,j->i", yy[idx], xx, optimize=False)
        mayores = np.count_nonzero(np.abs(scores) >= limite-1e-9)
        r.update(p=(mayores/len(idx) if modo == "exacta" else (mayores+1)/(len(idx)+1)),
                 sorteos=len(idx))
    return r


def cuadrada(t, variables, campo, diagonal=np.nan):
    m = pd.DataFrame(np.nan, index=variables, columns=variables, dtype=float)
    for f in t.itertuples():
        m.at[f.a, f.b] = m.at[f.b, f.a] = getattr(f, campo)
    for c in variables:
        m.at[c,c] = diagonal[c] if isinstance(diagonal, pd.Series) else diagonal
    return m.rename_axis("metabolito")


def estudiar(x, g, series, nombre, inferencia, destino):
    dest = Path(destino) / nombre
    dest.mkdir(parents=True, exist_ok=True)
    filas = []
    for a,b in itertools.combinations(x.columns, 2):
        filas.append(dict(a=a, b=b, **analizar_par(x[a],x[b],g,series,inferencia)))
    t = pd.DataFrame(filas)
    ok = t.p.notna()
    for metodo in ("bh", "by"):
        t["q_"+metodo] = np.nan
        if ok.any():
            t.loc[ok,"q_"+metodo] = false_discovery_control(t.loc[ok,"p"].to_numpy(), method=metodo)
    t.to_csv(dest/"pares.csv",index=False)
    for campo,diag in [("rho",pd.Series({c:rho(x[c].dropna().to_numpy(),x[c].dropna().to_numpy()) for c in x})),
                       ("n",x.count()),("p",np.nan),("q_bh",np.nan),("q_by",np.nan)]:
        cuadrada(t,x.columns,campo,diag).to_csv(dest/(campo+".csv"))
    ranking = pd.concat([t.rename(columns={"a":"objetivo","b":"atributo"}),
                         t.rename(columns={"a":"atributo","b":"objetivo"})],ignore_index=True)
    ranking["abs_rho"] = ranking.rho.abs()
    ranking = ranking.sort_values(["objetivo","abs_rho","n","atributo"],ascending=[True,False,False,True])
    ranking["orden"] = ranking.groupby("objetivo").abs_rho.rank(method="first",ascending=False)
    ranking.to_csv(dest/"ranking.csv",index=False)
    # Pares ilustrativos, no pruebas independientes tras elegir extremos del ranking.
    inventario = pd.read_csv(PUB / "inventario.csv").set_index("variable")
    etiquetas = inventario.original_label.to_dict()
    fig,axes = plt.subplots(2,2,figsize=(10,7),constrained_layout=True)
    for ax,y in zip(axes.flat,("fum","pep","s7p","succ")):
        candidatos=ranking[(ranking.objetivo==y)&ranking.rho.notna()]
        if candidatos.empty:
            ax.set_title(y+" · sin pares suficientes")
            ax.axis("off")
            continue
        f=candidatos.iloc[0]
        z=x[[y,f.atributo]].dropna()
        ax.scatter(z.iloc[:,1],z.iloc[:,0],s=24,color="#147572")
        ax.set(xlabel=etiquetas.get(f.atributo,f.atributo)+" (mM)",ylabel=etiquetas.get(y,y)+" (mM)",
               title=f"ρ={f.rho:.2f}; {f.n} pares, {f.grupos} grupos")
    fig.suptitle(nombre+" · relación con mayor |ρ| para cuatro objetivos")
    fig.savefig(dest/"relaciones.png",dpi=150)
    plt.close(fig)
    return t


def ejecutar():
    ish, ger, meta = leer_matriz("ishii"), leer_matriz("mmc2"), leer_matriz("metadatos")
    eleg = elegibilidad(ish,meta.grupo)
    cols=eleg.index[eleg.elegible]
    ish=ish[cols]
    raiz=SALIDA/"spearman"
    pares_i=estudiar(ish,meta.grupo.reindex(ish.index),meta.serie_familia.reindex(ish.index),
                      "Ishii",True,raiz)
    # Gerosa tiene ocho condiciones, no alcanza el umbral de entrenamiento de diez.
    # Aquí solo se exige disponibilidad por par para DESCRIBIR el panel homologado.
    pares_g=estudiar(ger,pd.Series(ger.index,index=ger.index),pd.Series("MMC2",index=ger.index),
                      "Gerosa_MMC2",False,raiz)
    for t in [pares_i,pares_g]:
        t["par"]=t.apply(lambda f:"|".join(sorted([f.a,f.b])),axis=1)
    comp=pares_i.merge(pares_g,on="par",suffixes=("_Ishii","_Gerosa"))
    comp["delta_rho"]=comp.rho_Gerosa-comp.rho_Ishii
    comp.to_csv(raiz/"comparacion_estudios.csv",index=False)
    return pares_i,pares_g
