import unittest

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from graficos_presentacion import huecos_reales, seleccion_tres, validacion_regla


class GraficosPresentacion(unittest.TestCase):
    def alturas(self, figura):
        self.addCleanup(plt.close, figura)
        return [[barra.get_height() for barra in serie] for serie in figura.axes[0].containers]

    def test_azar_usa_resumen_global_de_32_controles(self):
        tabla = pd.DataFrame([
            ["Todos", 40, 10, 1, 2, 3, 4],
            ["pep", 32, 2, 5, 6, 7, 8],
            ["Todos", 32, 20, .11, .19, .22, .33],
        ], columns=["objetivo", "controles_exigidos", "n", "MAE_Spearman_E", "MAE_control_E",
                    "MAE_Spearman_S", "MAE_control_S"])
        np.testing.assert_allclose(self.alturas(seleccion_tres(tabla)), [[.11, .22], [.19, .33]])

    def test_validacion_incluye_cuatro_pruebas_y_distingue_los_denominadores(self):
        tabla = pd.DataFrame([
            ["serie_con_patrones", "Regla/final", .10, .50],
            ["serie", "Regla/final", .20, .60],
            ["perturbacion", "Regla/final", .30, .70],
            ["patrones", "Regla/final", .40, .80],
            ["serie", "Control/Mediana", .99, .99],
        ], columns=["prueba", "clave", "cobertura_eventos", "cobertura_empirica90"])
        np.testing.assert_allclose(self.alturas(validacion_regla(tabla)), [[30, 20, 40, 10], [70, 60, 80, 50]])

    def test_huecos_cuenta_el_estado_final_y_conserva_categorias_vacias(self):
        cruce = pd.DataFrame([
            ["sustitucion_general", "abstencion", 7],
            ["abstencion", "abstencion", 2],
            ["abstencion", "estimacion_con_soporte", 4],
        ], columns=["estado_control", "estado", "casillas"])
        self.assertEqual(self.alturas(huecos_reales(cruce)), [[4, 0, 9]])
