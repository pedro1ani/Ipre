"""Predictores de un objetivo. Ningún modelo recibe la concentración que se quiere reconstruir."""
import warnings

import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.experimental import enable_iterative_imputer  # noqa: F401
from sklearn.impute import IterativeImputer, KNNImputer
from sklearn.linear_model import BayesianRidge, LinearRegression
from sklearn.preprocessing import StandardScaler

from protocolo.datos import SEMILLA
from .diseno import MIN_G, MIN_N

MOTIVOS = ["estimacion_con_soporte", "objetivo_sin_soporte", "panel_sin_atributos",
           "atributos_visibles_insuficientes", "donantes_insuficientes", "proteinas_sin_medir",
           "faltan_casos_completos", "dimension_o_rango_para_OLS", "resultado_no_fisico",
           "fuera_del_dominio_proteico", "mediana_general", "precision_sin_respaldo"]
OK, OBJ, VACIO, VISIBLE, DON, PROT, CASOS, DIM, NEG, DOM, GENERAL, IMPRECISO = range(len(MOTIVOS))


def limpio(v):
    return np.isfinite(v) & (v >= -1e-12)


def salidas(n, motivo):
    return np.full(n, np.nan), np.full(n, motivo, dtype=np.uint8)


def soporte(y, grupos):
    ok = np.isfinite(y)
    return ok.sum() >= MIN_N and len(np.unique(grupos[ok])) >= MIN_G and np.ptp(y[ok]) > 0


def visibles(q, nm, np_):
    m = np.isfinite(q[:, :nm]).sum(axis=1)
    p = np.isfinite(q[:, nm:]).sum(axis=1)
    return (m+p >= 2) & ((m > 0) if nm else True) & ((p > 0) if np_ else True)


def vecinos(y, x, q, nm, balance=True):
    """KNNImputer de sklearn, tres vecinos; el filtrado impide su respaldo automático por la media."""
    op, estado = salidas(len(q), VISIBLE)
    np_ = x.shape[1]-nm
    prueba = visibles(q, nm, np_)
    if not prueba.any():
        return op, estado
    sc = StandardScaler().fit(x)
    z, v = sc.transform(x), sc.transform(q)
    if balance and nm and np_:
        # Con ambos bloques completos su contribución nominal a la distancia cuadrática es igual.
        pesos = np.sqrt(np.r_[np.repeat(nm, nm), np.repeat(np_, np_)])
        z, v = z/pesos, v/pesos
    mz, mv = np.isfinite(z).astype(int), np.isfinite(v).astype(int)
    cm, cp = mv[:, :nm]@mz[:, :nm].T, mv[:, nm:]@mz[:, nm:].T
    aptos = (cm+cp >= 2) & np.isfinite(y)[None, :]
    if nm:
        aptos &= cm > 0
    if np_:
        aptos &= cp > 0
    estado[prueba] = DON
    buenas = prueba & (aptos.sum(axis=1) >= 3)
    for donantes in np.unique(aptos[buenas], axis=0):
        ix = buenas & (aptos == donantes).all(axis=1)
        train = np.column_stack([y[donantes], z[donantes]])
        query = np.column_stack([np.full(ix.sum(), np.nan), v[ix]])
        knn = KNNImputer(n_neighbors=3, keep_empty_features=True).fit(train)
        op[ix] = knn.transform(query)[:, 0]
        estado[ix] = OK
    return op, estado


def regresiones(y, x, q, nm, grupos, solo_bayes=False):
    """Proteínas completas; en Bayes las covariables metabólicas ausentes usan la mediana del ajuste."""
    n, nt = len(q), x.shape[1]
    p, rb = salidas(n, CASOS)
    l, rl = salidas(n, CASOS)
    sd = np.full(n, np.nan)
    rp = np.isfinite(x[:, nm:]).all(axis=1)
    tr = np.isfinite(y) & rp
    v = np.isfinite(q[:, nm:]).all(axis=1)
    rb[~v] = rl[~v] = PROT
    if not soporte(y[tr], grupos[tr]):
        return (p, rb, sd), (l, rl), []
    xt = x[tr]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        medianas = np.nanmedian(xt, axis=0)
        activas = np.nanmax(xt, axis=0) > np.nanmin(xt, axis=0)
    if not activas.any() or (nm and not activas[:nm].any()) or (nt > nm and not activas[nm:].any()):
        return (p, rb, sd), (l, rl), []
    # Al menos dos acompañantes medidos; basta uno en una regresión de una sola variable.
    cols = np.flatnonzero(activas)
    vis = np.isfinite(q[:, activas]).sum(axis=1) >= min(2, len(cols))
    if nm:
        vis &= np.isfinite(q[:, :nm][:, activas[:nm]]).any(axis=1)
    vb = v & vis
    rb[v & ~vis] = VISIBLE
    if vb.any():
        a = np.where(np.isfinite(xt), xt, medianas)[:, activas]
        sc = StandardScaler().fit(a)
        modelo = BayesianRidge().fit(sc.transform(a), y[tr])
        qs = np.where(np.isfinite(q[vb]), q[vb], medianas)[:, activas]
        pred, desv = modelo.predict(sc.transform(qs), return_std=True)
        p[vb], sd[vb], rb[vb] = pred, desv, OK
    if not solo_bayes:
        completa = np.isfinite(x).all(axis=1) & np.isfinite(y)
        vc = np.isfinite(q).all(axis=1)
        rl[v & ~vc] = VISIBLE
        if soporte(y[completa], grupos[completa]) and completa.sum() >= 3*nt+1:
            a = x[completa]
            sc = StandardScaler().fit(a)
            z = sc.transform(a)
            if np.linalg.matrix_rank(z) == nt and vc.any():
                l[vc] = LinearRegression().fit(z, y[completa]).predict(sc.transform(q[vc]))
                rl[vc] = OK
            else:
                rl[vc] = DIM
        else:
            rl[vc] = DIM
    for val, mot in [(p, rb), (l, rl)]:
        mala = (mot == OK) & ~limpio(val)
        mot[mala], val[mala] = NEG, np.nan
        val[np.isfinite(val)] = np.maximum(0, val[np.isfinite(val)])
    sd[~np.isfinite(p)] = np.nan
    return (p, rb, sd), (l, rl), cols.tolist()


def cadena(train, query):
    """Una cadena por panel; las proteínas son completas en train y en todas las consultas."""
    sc = StandardScaler().fit(train)
    z = sc.transform(train)
    modelo = IterativeImputer(max_iter=3, tol=.01, n_nearest_features=min(5, train.shape[1]-1),
                              initial_strategy="median", skip_complete=False, random_state=SEMILLA,
                              min_value=-sc.mean_/sc.scale_, keep_empty_features=True)
    with warnings.catch_warnings(record=True) as avisos:
        warnings.simplefilter("always", ConvergenceWarning)
        modelo.fit(z)
    val = sc.inverse_transform(modelo.transform(sc.transform(query)))
    ecuaciones = {}
    for etapa in modelo.imputation_sequence_:
        ecuaciones.setdefault(etapa.feat_idx, []).append(list(etapa.neighbor_feat_idx))
    return val, modelo.n_iter_, any(issubclass(a.category, ConvergenceWarning) for a in avisos), ecuaciones


def estimar_proteinas(p, consulta):
    """Sensibilidad independiente: los tres vecinos se buscan entre proteínas originalmente observadas."""
    x = p.to_numpy()
    q = consulta.to_numpy()
    activas = (p.count() >= 5) & (p.nunique() > 1)
    a = x[:, activas]
    v = q[:, activas]
    sc = StandardScaler().fit(a)
    z = sc.transform(a)
    knn = KNNImputer(n_neighbors=3, keep_empty_features=True).fit(z)

    def rellenar(orig):
        vt = sc.transform(orig[:, activas])
        estim = sc.inverse_transform(knn.transform(vt))
        # Evitar el respaldo de sklearn si ningún donante tiene un acompañante común.
        okv = np.isfinite(vt).astype(int)
        okt = np.isfinite(z).astype(int)
        hay_tres = ((okv @ okt.T) >= 2).astype(int) @ okt >= 3
        nuevo = orig.copy()
        nuevo[:, activas] = np.where(np.isfinite(orig[:, activas]),
                                     orig[:, activas], np.where(hay_tres, estim, np.nan))
        return nuevo
    return rellenar(x), rellenar(q)
