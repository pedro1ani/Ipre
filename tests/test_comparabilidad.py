import unittest

import numpy as np
import pandas as pd
from scipy.stats import PermutationMethod, false_discovery_control, mannwhitneyu

from ipre.comparabilidad import contraste_independiente, mannwhitney_predictores
from ipre.completar import disponibilidad
from ipre.matriz import Base


class Comparabilidad(unittest.TestCase):
    def test_exclusion_de_mixtas_direccion_y_empates(self):
        a = pd.Series([42., 4., 4., 9.], index=list("mabc"))
        b = pd.Series([10., 1., 1., 2.], index=list("mdef"))
        r = contraste_independiente(a, b)
        self.assertEqual((r["grupos_mixtos"], r["n_grupos_A"], r["n_grupos_B"]), ("m", 3, 3))
        exacta = mannwhitneyu(a.iloc[1:], b.iloc[1:], alternative="two-sided",
                              method=PermutationMethod(n_resamples=np.inf))
        self.assertEqual((r["U"], r["p"], r["r_biserial"]), (exacta.statistic, exacta.pvalue, 1.))
        self.assertEqual(r["mediana_A"], 4.)
        self.assertEqual(contraste_independiente(b, a)["r_biserial"], -1.)
        self.assertTrue(np.isnan(contraste_independiente(a.iloc[:2], b)["p"]))
        self.assertTrue(np.isnan(contraste_independiente(a*0, b*0)["p"]))

    def test_cultivos_y_bh_por_objetivo_y_contraste(self):
        base = Base()
        y = "comun:fum"
        m = disponibilidad(base, y)
        mw = mannwhitney_predictores(base, y, m)
        self.assertNotIn(y, set(mw.predictor))
        for _, g in mw.groupby("contraste"):
            p = g.p.dropna()
            np.testing.assert_allclose(g.loc[p.index, "q_BH"], false_discovery_control(p, method="bh"))
            self.assertTrue(g.loc[g.p.isna(), "q_BH"].isna().all())
        c = mw.query("contraste == 'Ishii' and estado == 'evaluable'").iloc[0]
        medidos = base.fisica[c.predictor].where(base.x[c.predictor].notna())
        ia = base.principal[m.loc[base.principal, "observado_mM"].gt(0)]
        ib = m.index[m.candidata]
        a = medidos.loc[ia].dropna().groupby(base.meta.grupo).median()
        b = medidos.loc[ib].dropna().groupby(base.meta.grupo).median()
        self.assertEqual(c.n_mediciones_B, medidos.loc[ib].count())
        self.assertEqual(c.U, contraste_independiente(a, b)["U"])
