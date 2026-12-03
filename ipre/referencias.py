"""Predicción del objetivo a partir de atributos medidos; no se reciclan imputaciones."""
import warnings

import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.experimental import enable_iterative_imputer  # noqa: F401
from sklearn.impute import IterativeImputer, KNNImputer, SimpleImputer
from sklearn.linear_model import BayesianRidge
from sklearn.metrics.pairwise import nan_euclidean_distances

from .regresiones import ajustar


def estimar(metodo, k, x, y, consulta, escala):
    n_consultas, p = consulta.shape
    ok = np.isfinite(y)
    if metodo == "mediana":
        if not ok.any():
            return None
        centro = SimpleImputer(strategy="median").fit(y[ok, None]).statistics_[0]
        return np.full(n_consultas, centro), {"n": int(ok.sum())}, {}
    if metodo == "ols":
        ajuste = ajustar(x, y, consulta, 0., escala)
        if ajuste is None:
            return None
        pred, ficha = ajuste
        return pred, ficha, {}
    if metodo == "iterativo":
        # Una consulta incompleta en sus covariables no se rellena para producir
        # otra estimación. Solo y se oculta; se entrena con donantes completos.
        ok &= np.isfinite(x).all(axis=1)
        if ok.sum() < 2*p + 2 or np.unique(y[ok]).size < 2 or (np.ptp(x[ok], axis=0) == 0).any():
            return None
        modelo = IterativeImputer(estimator=BayesianRidge(), initial_strategy="median",
                                  max_iter=10, tol=.001, random_state=42,
                                  skip_complete=False, sample_posterior=False)
        validas = np.isfinite(consulta).all(axis=1)
        pred = np.full(n_consultas, np.nan)
        sigma = np.full(n_consultas, np.nan)
        with warnings.catch_warnings(record=True) as avisos:
            warnings.simplefilter("always", ConvergenceWarning)
            modelo.fit(np.column_stack([y[ok], x[ok]]))
            if validas.any():
                q = np.column_stack([np.full(validas.sum(), np.nan), consulta[validas]])
                # El objetivo ocupa la columna 0. Todos sus vecinos son mediciones
                # completas, por lo que llegan intactos al último ajuste de esa columna.
                paso = next(p for p in reversed(modelo.imputation_sequence_) if p.feat_idx == 0)
                pred[validas], sigma[validas] = paso.estimator.predict(
                    q[:, paso.neighbor_feat_idx], return_std=True)
        return pred, {"n": int(ok.sum()), "iteraciones": modelo.n_iter_,
                      "aviso_convergencia": any(issubclass(w.category, ConvergenceWarning)
                                                for w in avisos)}, {"sigma_z": sigma}
    if metodo != "knn":
        raise ValueError(metodo)
    ok &= np.isfinite(x).any(axis=1)
    if ok.sum() < k or not np.isfinite(x[ok]).any(axis=0).all():
        return None
    donantes = np.column_stack([y[ok], x[ok]])
    q = np.column_stack([np.full(n_consultas, np.nan), consulta])
    pred = np.full(n_consultas, np.nan)
    detalles = {}
    if n_consultas:
        dist = nan_euclidean_distances(q, donantes)
        cantidad = np.isfinite(dist).sum(axis=1)
        elegibles = cantidad >= k
        if elegibles.any():
            pred[elegibles] = KNNImputer(n_neighbors=k).fit(donantes).transform(q[elegibles])[:, 0]
        detalles["donantes_con_solapamiento"] = cantidad
        detalles["distancia_vecino_k"] = np.where(elegibles, np.sort(dist, axis=1)[:, k-1], np.nan)
        detalles["atributos_compartidos_max"] = (
            np.isfinite(consulta).astype(int) @ np.isfinite(x[ok]).T.astype(int)).max(axis=1)
    return pred, {"n": int(ok.sum()), "vecinos": k}, detalles
