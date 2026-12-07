"""Verificaciones de los denominadores de los escenarios y de la lectura de exportaciones."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from ipre.vistas_globales import cargar, escenarios


class Vistas(unittest.TestCase):
    def test_retirar_series_influyentes_conserva_los_pares_y_sus_pesos(self):
        p = pd.DataFrame(
            {
                "serie": ["tri", "tri", "beneficio", "otra", "sin_par"],
                "trietanolamina": [True, True, False, False, False],
                "comun": [True, True, True, True, False],
                "regla_mM": [101.0, 3.0, 1.0, 2.0, np.nan],
                "mediana_mM": [2.0, 2.0, 7.0, 2.0, 1.0],
                "error_regla_mM": [100.0, 2.0, 0.0, 1.0, np.nan],
                "error_mediana_mM": [1.0, 1.0, 6.0, 1.0, 0.0],
            }
        )
        q = pd.DataFrame(
            {
                "serie": ["tri", "beneficio", "otra", "sin_par"],
                "trietanolamina": [True, False, False, False],
                "resultado": ["deterioro", "mejora", "empate", "sin_comparacion"],
                "delta_MAE_mM": [50.0, -6.0, 0.0, np.nan],
            }
        )
        t, mayor = escenarios(p, q)
        t = t.set_index("escenario")
        self.assertEqual(mayor.serie, "beneficio")
        self.assertEqual(t.at["todas", "comunes"], 4)
        self.assertEqual(t.at["todas", "series_comparables"], 3)
        self.assertAlmostEqual(t.at["todas", "MAE_macro_regla_mM"], (51 + 0 + 1) / 3)
        self.assertEqual(t.at["sin_trietanolamina_ni_mayor_mejora", "comunes"], 1)
        self.assertEqual(t.at["sin_mayor_mejora", "pares_excluidos"], 1)
        t, _ = escenarios(p[~p.trietanolamina], q[~q.trietanolamina])
        self.assertNotIn("sin_trietanolamina", set(t.escenario))

    def test_copias_descargadas_e_inventario_parcial(self):
        with TemporaryDirectory() as tmp, patch("ipre.vistas_globales.texto") as aviso:
            ruta = Path(tmp)
            self.assertEqual(cargar(ruta), {})
            self.assertIn("python -m ipre.analisis_global", aviso.call_args.args[0])
            for nombre in ("caracterizacion_series", "reconciliacion", "mapa_faltantes"):
                (ruta / f"{nombre}(1).csv").write_text("version\noriginal\n", encoding="utf-8")
            self.assertEqual(cargar(ruta)["mapa_faltantes"].version.tolist(), ["original"])
            (ruta / "mapa_faltantes(2).csv").write_text("version\ncopia\n")
            with self.assertRaisesRegex(ValueError, "varias copias"):
                cargar(ruta)
            (ruta / "mapa_faltantes.csv").write_text("version\nseleccionada\n")
            self.assertEqual(cargar(ruta)["mapa_faltantes"].version.tolist(), ["seleccionada"])
