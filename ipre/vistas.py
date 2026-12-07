"""Convenciones gráficas de los dos notebooks. La exportación es optativa."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from IPython.display import Markdown, display

MEDIDO = "#254c75"
ESPECIFICA = "#08766f"
MEDIANA = "#bd651d"
ABSTENCION = "#858b94"
MEJORA = "#28734d"
DETERIORO = "#a33c49"
ESTADOS = {
    "estimacion_especifica": "Específica",
    "sustitucion_general": "Mediana",
    "abstencion": "Abstención",
}
COLORES = dict(zip(ESTADOS, [ESPECIFICA, MEDIANA, ABSTENCION]))
METODOS = {"knn": "KNN", "ols": "OLS", "iterativo": "BayesianRidge", "mediana": "Mediana"}
COLOR_METODO = {"knn": ESPECIFICA, "ols": "#447fa9", "iterativo": "#735693", "mediana": MEDIANA}


def texto(mensaje):
    display(Markdown(str(mensaje)))


def numero(valor, decimales=3):
    if pd.isna(valor):
        return "s/d"
    return f"{valor:,.{decimales}f}".translate(str.maketrans({".": ",", ",": "."}))


def tabla(datos, nombres=None):
    if len(datos) == 0:
        texto("Sin registros para esta comparación.")
        return
    etiquetas = {
        "id": "Configuración",
        "orden_tolerancia_5": "Orden interno",
        "n": "n",
        "intentos": "Intentos",
        "cobertura": "Cobertura (fracción)",
        "n_nucleo": "Pares del núcleo",
        "MAE_nucleo_mM": "MAE en núcleo (mM)",
        "pares_ref": "Pares con referencia",
        "MAE_ref_pareado_mM": "MAE referencia (mM)",
        "MAE_alt_pareado_mM": "MAE alternativa (mM)",
        "limite_5_mM": "Límite interno (mM)",
        "huecos_con_respuesta": "Faltantes internos con respuesta",
        "MAE_mM": "MAE (mM)",
        "RMSE_mM": "RMSE (mM)",
        "R2_mM": "R²",
        "sesgo_mM": "Sesgo (mM)",
        "grupo": "Perturbación",
        "serie": "Serie",
        "muestra": "Cultivo",
        "metodo": "Método",
        "prioridad": "Prioridad",
        "motivo": "Motivo",
        "n_pares": "Mediciones simultáneas",
        "n_ishii_principal": "Pares en Ishii principal",
        "n_huecos_con_atributo": "Faltantes con predictor",
        "n_huecos": "Faltantes",
        "rho": "ρ",
        "pred_mM": "Predicción (mM)",
        "verdad_mM": "Medición (mM)",
        "inferior_mM": "Límite inferior (mM)",
        "superior_mM": "Límite superior (mM)",
        "sigma_z": "Desv. predictiva (z)",
        "sigma_log": "Desv. predictiva (ln)",
        "delta_MAE_mM": "Cambio del MAE (mM)",
        "delta_relativo_pct": "Cambio del MAE (%)",
        "MAE_regla_mM": "MAE regla (mM)",
        "MAE_mediana_mM": "MAE mediana (mM)",
        "comunes": "Pares",
        "MAE_macro_regla_mM": "MAE macro regla (mM)",
        "MAE_macro_mediana_mM": "MAE macro mediana (mM)",
        "positiva": "Cultivos positivos",
        "completados": "Completados",
        "faltantes_elegibles": "Faltantes elegibles",
    }
    vista = datos.rename(columns={**etiquetas, **(nombres or {})}).reset_index(drop=True)
    with pd.option_context(
        "display.max_rows",
        max(12, len(vista)),
        "display.max_columns",
        None,
        "display.float_format",
        lambda x: f"{x:.5g}".replace(".", ","),
    ):
        display(vista)


class Figuras:
    def __init__(self, destino=None, vector=False):
        self.destino = Path(destino) if destino else None
        self.vector = vector

    def mostrar(self, fig, nombre, lectura):
        if self.destino:
            self.destino.mkdir(parents=True, exist_ok=True)
            fig.savefig(self.destino / f"{nombre}.png", dpi=320, bbox_inches="tight", facecolor="white")
            if self.vector:
                fig.savefig(self.destino / f"{nombre}.svg", bbox_inches="tight", facecolor="white")
        display(fig)
        plt.close(fig)
        texto(lectura)


def grafico(titulo, ancho=9, alto=4, filas=1, columnas=1, **kwargs):
    fig, ejes = plt.subplots(filas, columnas, figsize=(ancho, alto), layout="constrained", **kwargs)
    fig.suptitle(titulo, fontsize=14, fontweight="bold", color="#18354d")
    for ax in np.atleast_1d(ejes).flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
        ax.set_axisbelow(True)
    return fig, ejes
