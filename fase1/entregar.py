"""Empaqueta los resultados de los tres bloques para consultarlos en otro equipo."""
from hashlib import sha256
from zipfile import ZIP_DEFLATED, ZipFile

import pandas as pd

from protocolo.datos import PRIV, RAIZ
from .asociaciones import SALIDA


def tabla(datos, columnas):
    def formato(v):
        if pd.isna(v):
            return "—"
        if isinstance(v, float):
            return f"{v:.4f}".replace(".", ",")
        return str(v)
    filas = [columnas, ["---"] * len(columnas), *datos[columnas].itertuples(index=False, name=None)]
    return "\n".join("| " + " | ".join(map(formato, fila)) + " |" for fila in filas)


def texto_resultados():
    p = SALIDA
    aplicacion = pd.read_csv(p/"baseline_huecos_reales.csv").query("objetivo == 'TODOS'")
    pares = pd.read_csv(p/"spearman/Ishii/pares.csv")
    comparacion = pd.read_csv(p/"baseline_vs_spearman.csv")
    anidada = comparacion.query("estrategia == 'Anidada' and tipo == 'individual' and referencia == 'Ponderada_canonica'")
    jaccard = pd.read_csv(p/"estabilidad_por_estrategia.csv")
    decisiones = pd.read_csv(p/"decisiones_30_cultivos.csv")
    cubiertas = pd.read_csv(p/"spearman_threshold_analysis.csv").query(
        "tipo == 'individual' and estrategia == 'Anidada'")
    contraste = pd.read_csv(p/"comparacion_pareada_por_objetivo.csv.gz")
    ejemplos = contraste.query("tipo == 'individual' and estrategia == 'Anidada' and referencia == 'Ponderada' "
                                "and metodo == 'KNN' and objetivo in ['fum','pep','s7p','succ','cit','ade','atp']")
    sin_filtro = comparacion.query("tipo == 'individual' and metodo == 'BayesianRidge' and estrategia == 'S0' "
                                   "and referencia == 'Ponderada_canonica'")
    datos = [
        "# Fase I · Selección estadística de predictores de metabolitos",
        "La prueba principal aparta las perturbaciones completas de los cultivos que se usan para evaluar. "
        "La prueba por serie cambia además el contexto de medición. Todas las verdades son mediciones originales de Ishii.",
        "## 1 · Qué alcanza a imputar el control",
        "El panel contiene 135 señales, 30 cultivos, 3.402 posiciones medidas y 648 huecos. "
        "La cobertura de una mediana describe disponibilidad de una referencia general, no apoyo específico del cultivo.",
        tabla(aplicacion, ["metodo","resueltas","pendientes","objetivos_con_respuesta"]),
        "Las concentraciones en mM de la base SQLite se cotejan por identificador. Para saber qué se midió en "
        "cada fuente, abra auditoria_base_datos.csv; para reconstruir el error, baseline_predicciones.csv. "
        "El control se recalculó con las máscaras originales. baseline_config.json registra el entorno y las huellas de los archivos.",
        "## 2 · Qué metabolitos varían juntos",
        f"En Ishii hay {len(pares):,} pares únicos. Se pudo estimar ρ en {pares.rho.count():,} y realizar "
        f"una prueba de permutación en {pares.p.count():,}. Al 5 %, {pares.q_bh.le(.05).sum()} superan BH y "
        f"{pares.q_by.le(.05).sum()} superan BY. La segunda corrección es más conservadora.",
        "El ranking incluye n y grupos porque una correlación alta de cinco cultivos no equivale a otra de treinta. "
        "Gerosa se analiza por separado y de forma descriptiva. En las matrices de p y q, una casilla vacía significa sin prueba.",
        "![Dispersión de concentraciones de Ishii](spearman/Ishii/relaciones.png)",
        "## 3 · Qué cambia al elegir los predictores",
        "El control usa hasta tres predictores clasificados por |ρ| × fracción de mediciones emparejadas. "
        "KNN se contrasta aquí con KNN3 de control; puede elegir tres o cinco vecinos internamente. "
        "El archivo por objetivo también permite contrastarlo con KNN5. ΔMAE negativo favorece al candidato; "
        "el IC95 se obtiene remuestreando perturbaciones completas. Cada fila usa la intersección de ese par de métodos.",
        tabla(anidada, ["vista","metodo","n_comunes","solo_candidato","solo_control","MAE_mM","MAE_control_mM",
                        "delta_MAE_mM","IC95_delta_inf","IC95_delta_sup"]),
        "Otro contraste responde directamente si ayuda conservar todos los atributos en la regresión bayesiana directa:",
        tabla(sin_filtro, ["vista","n_comunes","solo_candidato","solo_control","delta_MAE_mM","IC95_delta_inf","IC95_delta_sup"]),
        "![Diferencia de error en mM](error_pareado.png)",
        "Las bandas nuevas usan errores internos (nominal 90 %). Su cobertura es la fracción de aciertos entre "
        "las bandas emitidas; además se informa cuántas se pudieron emitir. No se mezclan con los intervalos "
        "posteriores al 95 % del control ni con la desviación condicional de Bayesian Ridge.",
        tabla(cubiertas, ["vista","metodo","intentos","predichas","con_intervalo","cobertura_intervalo","ancho_mediano_mM"]),
        "El índice de Jaccard mide si reaparecen los mismos predictores entre bloques externos (1 = idénticos). "
        "Los paneles grandes tienden a repetir más variables, lo que por sí solo no implica menor error.",
        tabla(jaccard, ["estrategia","median","mean"]),
        "La siguiente tabla cuenta decisiones internas al disponer de los 30 cultivos. No usa los errores externos "
        "para volver a elegir y no constituye una validación adicional. El archivo protocolo_por_objetivo.csv enumera cada caso.",
        tabla(decisiones, ["familia","metodo","estrategia","razon","objetivos"]),
        "## Cómo consultar un objetivo",
        "Ejemplos para KNN: MAE en mM de la elección interna y del control, exactamente en las mismas casillas. "
        "Los tamaños muy pequeños (por ejemplo, citrato) impiden generalizar el orden de los métodos.",
        tabla(ejemplos, ["objetivo","vista","comunes","grupos_comunes","MAE_mM","MAE_control_mM","solo_control"]),
        "Busque primero su nombre en diccionario_metabolitos.csv. Luego identifique sus correlaciones y pares "
        "en spearman/Ishii/ranking.csv. Finalmente abra comparacion_pareada_por_objetivo.csv.gz y compare "
        "el error en las mismas celdas, los grupos y las abstenciones. Un hueco real carece de verdad para medir su error.",
        "La carpeta de trabajo permanece en mM. El ZIP contiene tablas, figuras, decisiones, documentación y el "
        "manifiesto SHA-256. El código y las bases originales se consultan en el repositorio.",
    ]
    return "\n\n".join(datos) + "\n"


def empaquetar():
    carpeta = SALIDA
    informe = carpeta/"LEER_PRIMERO.md"
    informe.write_text(texto_resultados(), encoding="utf-8")
    archivos = [a for a in sorted(carpeta.rglob("*")) if a.is_file()
                and "particiones" not in a.relative_to(carpeta).parts and a.name != "SHA256.txt"]
    requeridos = {"auditoria_base_datos.csv","baseline_metricas.csv","baseline_atributos.csv","baseline_config.json",
                  "baseline_predicciones.csv","spearman_feature_selection.csv","spearman_threshold_analysis.csv",
                  "feature_selection_stability.csv","baseline_vs_spearman.csv","protocolo_por_objetivo.csv"}
    assert requeridos.issubset({a.name for a in archivos})
    destino = carpeta.parent/"IPre_Fase_I_resultados.zip"
    with ZipFile(destino, "w", compression=ZIP_DEFLATED, compresslevel=6) as z:
        huellas = []
        entradas = [(a, a.relative_to(carpeta).as_posix()) for a in archivos]
        for pred in sorted((carpeta/"particiones").glob("*/pred.csv.gz")):
            fold = pred.parent.name
            entradas.append((pred, f"particiones/{fold}/pred.csv.gz"))
            entradas.append((PRIV/"particiones"/fold/"consultas.csv", f"particiones/{fold}/mascaras.csv"))
        for archivo, nombre in entradas:
            z.write(archivo, nombre)
            huellas.append(f"{sha256(archivo.read_bytes()).hexdigest()}  {nombre}")
        metodo = (RAIZ/"fase1"/"README.md").read_text(encoding="utf-8")
        for versionada, local in [("resultados/error_pareado.png","error_pareado.png"),
                                  ("resultados/metricas_globales.csv","spearman_threshold_analysis.csv"),
                                  ("resultados/efecto_pareado_global.csv","baseline_vs_spearman.csv")]:
            metodo = metodo.replace(versionada, local)
        contenido = metodo.encode("utf-8")
        z.writestr("METODO.md", contenido)
        huellas.append(f"{sha256(contenido).hexdigest()}  METODO.md")
        z.writestr("SHA256.txt", "\n".join(huellas)+"\n")
    return destino


if __name__ == "__main__":
    print(empaquetar())
