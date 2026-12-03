import unittest

import numpy as np
from scipy.stats import norm
from sklearn.experimental import enable_iterative_imputer  # noqa: F401
from sklearn.impute import IterativeImputer
from sklearn.linear_model import BayesianRidge

from ipre.referencias import estimar
from ipre.transformar import a_mM, intervalo_nativo


class Incertidumbre(unittest.TestCase):
    def test_mismo_estimador_y_orden_del_iterativo(self):
        rng = np.random.default_rng(17)
        x = rng.normal(size=(24, 3))
        y = x @ [2., -.2, .8] + rng.normal(0, .2, 24)
        x[1, 1], y[4] = np.nan, np.nan
        ok = np.isfinite(x).all(axis=1) & np.isfinite(y)
        q = np.array([[.2, 1., -3.], [4., -1., .3], [1., np.nan, 2.]])
        ocultas = np.column_stack([np.full(2, np.nan), q[:2]])
        modelo = IterativeImputer(estimator=BayesianRidge(), initial_strategy="median",
                                  max_iter=10, tol=.001, random_state=42, skip_complete=False,
                                  sample_posterior=False).fit(np.column_stack([y[ok], x[ok]]))
        paso = next(p for p in reversed(modelo.imputation_sequence_) if p.feat_idx == 0)
        punto, sigma = paso.estimator.predict(ocultas[:, paso.neighbor_feat_idx], return_std=True)
        pred, ficha, local = estimar("iterativo", 0, x, y, q, 1.)
        self.assertEqual(ficha["n"], ok.sum())
        np.testing.assert_allclose(pred[:2], modelo.transform(ocultas)[:, 0])
        np.testing.assert_allclose(pred[:2], punto)
        np.testing.assert_allclose(local["sigma_z"][:2], sigma)
        self.assertTrue(np.isnan(pred[2]) and np.isnan(local["sigma_z"][2]))
        for metodo in ["mediana", "knn", "ols"]:
            self.assertNotIn("sigma_z", estimar(metodo, 3, x, y, q, 1.)[2])

    def test_limites_en_escala_fisica(self):
        z, s = np.array([-1., .5]), np.array([.3, .8])
        info = intervalo_nativo(z, s, -.4, 1.7)
        punto = a_mM(z, -.4, 1.7)
        np.testing.assert_allclose(info["sigma_log"], 1.7*s)
        for signo, clave in [(-1, "inferior_mM"), (1, "superior_mM")]:
            np.testing.assert_allclose(np.log(info[clave]/punto), signo*norm.ppf(.95)*1.7*s)
        self.assertTrue((info["inferior_mM"] > 0).all())
        self.assertTrue((info["superior_mM"] - punto > punto - info["inferior_mM"]).all())
        np.testing.assert_allclose(info["amplitud_mM"], info["superior_mM"]-info["inferior_mM"])
