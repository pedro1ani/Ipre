"""Casos donde confundir cobertura con precisión o repetir una máscara cambiaría la conclusión."""
import unittest

import numpy as np
import pandas as pd

from fase3.aporte import juzgar
from fase3.comparaciones import comparar_eventos
from fase3.controles_panel import paneles_aleatorios
from fase3.diseno import BASE, CLAVES, KNN_BASE
from fase3.regla import aplicar_reglas
from fase3.trazabilidad import firma_decisiones


class AporteDeDatos(unittest.TestCase):
    def test_ventaja_necesita_cultivos_grupos_y_cobertura_sobre_los_del_control(self):
        n = 15
        x = np.arange(n)
        y = np.ones(n)
        res = juzgar(y, y, y+1, x % 10, x, x % 3)
        self.assertTrue(res["habilitada"])
        pred = np.where(x < 10, y, np.nan)
        self.assertFalse(juzgar(y, pred, y+1, x, x, x % 3)["habilitada"])
        self.assertFalse(juzgar(y, y, y+1, x % 7, x, x % 3)["habilitada"])
        self.assertFalse(juzgar(y, y+1, y, x, x, x % 3)["habilitada"])

    def test_controles_aleatorios_igualan_disponibilidad_no_la_verdad(self):
        pares = pd.Series([12, 12, 12, 9, 9, 7], index=list("abcdef"))
        draws = paneles_aleatorios(pares, list("abd"), np.random.default_rng(11))
        self.assertEqual(len(draws), 40)
        self.assertGreater(len(set(draws)), 1)
        for panel in draws:
            self.assertEqual(sorted(pares[list(panel)]), [9, 12, 12])
            self.assertEqual(len(set(panel)), 3)

    def test_extension_requiere_evidencia_propia_y_no_usa_la_verdad_externa(self):
        q = pd.DataFrame(dict(cultivo=["x"], objetivo=["pep"], perfil=["p"], IQR_train=[1.]))
        reglas = pd.DataFrame(dict(objetivo=["pep"], perfil=["todos"], clave=[BASE], orden=[1],
                                  radio90=[.4], motivo=["general"], habilitada=[True]))
        filtros = pd.DataFrame(dict(objetivo=["pep"], perfil=["p"], clave=[KNN_BASE], caso=["extension"],
                                    habilitada=[True], radio90=[.3], motivo=["ventaja"]))
        pred = np.full((1, len(CLAVES)), np.nan)
        pred[0, CLAVES.index(KNN_BASE)] = 1
        pred[0, CLAVES.index(BASE)] = .8
        motivo = np.zeros(pred.shape, dtype=int)
        def decidir(q, f):
            return aplicar_reglas(q, pred, motivo, pred*np.nan, reglas, aportes=f).iloc[0]
        a = decidir(q, filtros)
        self.assertEqual((a.clave, a.caso_aporte, a.referencia_aporte),
                         (KNN_BASE, "extension", "M0/KNN3"))
        self.assertEqual(a.pred, decidir(q.assign(verdad=1e8), filtros).pred)
        self.assertEqual(decidir(q, filtros.assign(habilitada=False)).clave, BASE)
        pred[0, CLAVES.index("M0/KNN3")] = .7
        self.assertEqual(decidir(q, filtros).clave, BASE)

    def test_distingue_eventos_exclusivos_y_casillas_estrictamente_nuevas(self):
        # Un cultivo tiene un evento común y uno exclusivo; no es una casilla adicional.
        a = pd.DataFrame(dict(prueba="patrones", objetivo="pep", perfil="p", grupo=["g", "g", "h", "i", "i"],
                              cultivo=["x", "x", "y", "z", "z"], verdad=1., pred=[2., 4., 3., 1., np.nan],
                              lo90=0., hi90=3.))
        b = a.assign(pred=[1., np.nan, np.nan, np.nan, 1.])
        d = comparar_eventos(a, b).query("perfil=='todos'").iloc[0]
        self.assertEqual((d.eventos_solo_alt, d.casillas_solo_alt, d.casillas_comun,
                          d.casillas_ambas_en_mascaras_distintas), (3, 1, 1, 1))
        self.assertAlmostEqual(d.solo_alt_alt_mae_mM, 2.)
        self.assertAlmostEqual(d.comun_ref_mae_mM, 0.)
        self.assertTrue(np.isnan(d.p_signos))
        with self.assertRaises(ValueError):
            comparar_eventos(a, b.iloc[::-1])

    def test_firma_detecta_cambiar_motivo_sin_cambiar_la_cantidad(self):
        from fase3.trazabilidad import CATEGORIAS, NUMEROS
        z = pd.DataFrame([dict(cultivo="x", objetivo="pep", **dict.fromkeys(CATEGORIAS, "m"),
                               **dict.fromkeys(NUMEROS, 1.0))])
        self.assertNotEqual(firma_decisiones(z), firma_decisiones(z.assign(motivo="distinto")))
        self.assertNotEqual(firma_decisiones(z), firma_decisiones(z.assign(lo90=.1)))
