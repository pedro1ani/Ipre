# IPre | Imputación de concentraciones intracelulares de metabolitos en *Escherichia coli*

**Aprendizaje automático y análisis estadístico**

Este proyecto desarrolla y evalúa una metodología para estimar concentraciones intracelulares de metabolitos que no fueron detectados en determinados cultivos de *Escherichia coli*. Para ello, utiliza mediciones experimentales de otros metabolitos, proteínas, ARN mensajero (ARNm), flujos metabólicos y variables fisiológicas, cuando estas se encuentran disponibles y aportan información predictiva.

 Se busca establecer **qué información permite realizar una estimación, qué tan bien generaliza el método a condiciones experimentales no utilizadas durante su ajuste y qué limitaciones presenta la concentración estimada**. El proyecto combina selección de atributos, comparación de modelos, validación cruzada, incertidumbre predictiva nativa y diagnóstico de comparabilidad experimental.


## Cuadernos de análisis

| Pregunta | Cuaderno | Datos que utiliza |
|---|---|---|
| ¿Por qué se eligió este método para esta serie y qué pasó con cada faltante? | [Metodología individual](notebooks/analisis.ipynb) | Ejecuta el protocolo desde las fuentes del repositorio para el identificador elegido. PEP permite seguir un modelo específico y su respaldo. |
| ¿Cuánta información recupera el protocolo en Ishii y con qué error externo? | [Resultados globales](notebooks/analisis_global.ipynb) | Lee los CSV de `resultados/global_ishii/`. Comprueba los denominadores y produce las figuras y tablas para el informe. |

Instale las dependencias con `python -m pip install -r requirements.txt`. Abra un cuaderno en Jupyter o VS Code, seleccione ese entorno de Python y ejecute todas las celdas. Para el global, copie la exportación existente en `resultados/global_ishii/` o ajuste `DIRECTORIO_CSV` en la primera celda. Si comienza desde los datos originales puede generar esa exportación una vez con `python -m ipre.analisis_global`. El cuaderno individual acepta el nombre o el identificador de una serie. Una búsqueda ambigua devuelve los identificadores entre los cuales elegir.

`EXPORTAR` guarda PNG a 320 dpi en `resultados/figuras_informe/`. `EXPORTAR_SVG` añade una versión vectorial. Los dos notebooks se distribuyen con las salidas vacías. Los resultados por cultivo y las figuras se generan localmente. La prueba de los dos notebooks ejecuta kernels nuevos y reutiliza el caso individual para ejercitar la lectura global con una exportación reducida.

La evaluación global abarca las 579 series de los 30 cultivos principales de Ishii. En las siguientes secciones, las tablas de los seis objetivos de comprobación corresponden a ese subconjunto. Para el inventario, la cobertura y la validación pareada del conjunto completo, consulte la guía global. [Resultados globales](ANALISIS_GLOBAL.md) · [Metodología técnica](METODO.md) · [Auditoría de fuentes](auditoria/README.md) · [Seis objetivos](resultados/comparacion_seis.csv) · [Verificación automatizada](.github/workflows/verificar.yml).

## Índice

1. [Problema de investigación y objetivos](#1-problema-de-investigación-y-objetivos)
2. [Fuentes experimentales y alcance](#2-fuentes-experimentales-y-alcance)
3. [Diagrama del flujo metodológico](#3-diagrama-del-flujo-metodológico)
4. [Preparación de datos y elegibilidad](#4-preparación-de-datos-y-elegibilidad)
5. [Selección de atributos mediante Spearman](#5-selección-de-atributos-mediante-spearman)
6. [Métodos de imputación](#6-métodos-de-imputación)
7. [Validación y métricas](#7-validación-y-métricas)
8. [Protocolo de decisión adaptativa](#8-protocolo-de-decisión-adaptativa)
9. [Incertidumbre predictiva de BayesianRidge](#9-incertidumbre-predictiva-de-bayesianridge)
10. [Comparabilidad y soporte experimental](#10-comparabilidad-y-soporte-experimental)
11. [Análisis pre y post imputación](#11-análisis-pre-y-post-imputación)
12. [Resultados y conclusiones experimentales](#12-resultados-y-conclusiones-experimentales)
13. [Estructura del repositorio](#13-estructura-del-repositorio)
14. [Archivos de resultados y visualizaciones](#14-archivos-de-resultados-y-visualizaciones)
15. [Instalación y ejecución](#15-instalación-y-ejecución)
16. [Reproducibilidad, límites y cierre](#16-reproducibilidad-límites-y-cierre)
17. [Referencias](#17-referencias)

## 1. Problema de investigación y objetivos

### 1.1. Contexto

Las concentraciones intracelulares de metabolitos describen una parte del estado metabólico de una célula. Su cuantificación experimental puede presentar ausencias por limitaciones de detección, características del ensayo o decisiones del diseño experimental. En una matriz de datos, estas ausencias impiden observar completamente el comportamiento de cada serie y pueden dificultar análisis posteriores.

Una imputación consiste en estimar un valor faltante utilizando información disponible. No equivale a medir nuevamente el metabolito ni permite conocer con certeza su concentración real. En particular, una celda sin detección no debe interpretarse automáticamente como concentración cero, ni asumirse que todos los mecanismos de ausencia son equivalentes.

El proyecto estudia la posibilidad de aprovechar relaciones entre series experimentales para estimar esas concentraciones. Por ejemplo, si se dispone de concentraciones de CDP y fumarato en ciertos cultivos, puede evaluarse si la primera variable aporta información para estimar fumarato en otros cultivos donde solo CDP está medido.

### 1.2. Objetivo general

Desarrollar una metodología reproducible y adaptativa por serie intracelular que permita estudiar la factibilidad de imputar concentraciones faltantes de *E. coli*, utilizando información experimental disponible y evaluando tanto la calidad predictiva como las limitaciones de las estimaciones.

### 1.3. Preguntas que responde el proyecto

| Pregunta | Herramienta o resultado |
|---|---|
| ¿Qué mediciones faltan y cuáles pueden considerarse candidatas? | Auditoría de identidad, códigos de ausencia y disponibilidad. |
| ¿Qué variables podrían aportar información? | Correlación de Spearman y disponibilidad de atributos. |
| ¿Qué modelo conviene utilizar para un objetivo determinado? | Validación cruzada agrupada y selección adaptativa. |
| ¿Añadir proteínas, ARNm, flujos o Gerosa mejora las estimaciones? | Comparaciones pareadas frente a configuraciones de referencia. |
| ¿Qué incertidumbre individual entrega el modelo? | Desviación predictiva nativa de `BayesianRidge`, cuando corresponde. |
| ¿Los candidatos se parecen experimentalmente a los donantes? | Mann–Whitney U y diagnóstico de soporte por cultivo. |
| ¿Cuántas ausencias pueden completarse? | Cobertura de imputación y registro de abstenciones. |
| ¿Qué ocurre con las propiedades estadísticas de la serie? | Comparación descriptiva pre y post imputación. |

### 1.4. Conceptos básicos

- **Objetivo:** serie analítica intracelular cuya concentración se desea estimar.
- **Predictor o atributo:** variable experimental utilizada como entrada al modelo.
- **Cultivo donante:** observación con el objetivo medido y los atributos requeridos, según el método.
- **Cultivo candidato:** observación con una ausencia elegible del objetivo.
- **Perturbación:** grupo experimental utilizado para evitar que cultivos relacionados se repartan entre entrenamiento y evaluación.
- **Estimación específica:** predicción que emplea información medida del cultivo candidato.
- **Sustitución general:** valor de respaldo obtenido mediante mediana, sin utilizar atributos particulares del cultivo.
- **Abstención:** decisión de no generar una estimación cuando la ausencia, identidad, regla o información disponible no lo permiten.

## 2. Fuentes experimentales y alcance

El proyecto integra datos de Ishii y Gerosa conservando su origen, identidad analítica y condiciones experimentales. La matriz de trabajo contiene 42 filas y 1.750 series analíticas, además de dos covariables experimentales.

| Fuente o cohorte | Filas | Función |
|---|---:|---|
| Ishii, cultivos principales | 30 | Cohorte objetivo de imputación y validación. |
| Ishii, WT a otras diluciones | 4 | Descripción y exploración; no se incluyen como donantes del entrenamiento principal. |
| Gerosa, MMC2 estacionario | 8 | Donantes adicionales potenciales para objetivos homologados, bajo la configuración B. |
| MMC3 y MMC4 | — | Material dinámico y anotaciones de referencia; no se incorporan al entrenamiento transversal. |

El catálogo contiene 602 series intracelulares distintas: 579 en Ishii, 43 en MMC2 y 20 correspondencias homologadas entre ambos. Las series pueden corresponder a un mismo compuesto medido con distintos ensayos o corridas; por tanto, estos recuentos no representan necesariamente moléculas químicamente únicas.

La correspondencia entre fuentes se establece mediante [`auditoria/homologacion_maestra.csv`](auditoria/homologacion_maestra.csv). No se combinan automáticamente variables solo porque tienen el mismo nombre. Se considera el analito, el compartimento, el protocolo y la evidencia de homologación. Las series no homologadas conservan identidades separadas.

### Información utilizada

| Familia | Ejemplos de información | Función |
|---|---|---|
| Metabolitos | Concentraciones intracelulares y extracelulares | Objetivos intracelulares y predictores. |
| Proteínas | Abundancias experimentales por corrida | Predictores potenciales. |
| ARNm | Mediciones transcriptómicas por serie | Predictores potenciales. |
| Flujos e intercambios | Flujos metabólicos y tasas de intercambio | Predictores potenciales; se conservan signos y unidades. |
| Otras variables | Tasa de consumo de oxígeno, biomasa y condiciones fisiológicas cuantificadas | Predictores potenciales. |

Las concentraciones de metabolitos se expresan en milimolar (mM). Para Gerosa, el factor documentado de volumen citosólico es 2,3 mL por gramo de peso seco. Así, una abundancia en µmol/g de peso seco se divide por 2,3 para obtener µmol/mL, equivalente numéricamente a mM. La evidencia del factor se encuentra en [`data/factor_evidence.txt`](data/factor_evidence.txt). No se utiliza un cociente histórico respecto de una concentración de referencia de Gerosa.

La conversión de unidades y la estandarización permiten trabajar con datos en escalas coherentes, pero no eliminan por sí solas las diferencias fisiológicas, instrumentales o de diseño entre estudios.

## 3. Diagrama del flujo metodológico

```mermaid
flowchart TD
    A[Fuentes originales: Ishii y Gerosa] --> B[SQLite, metadatos y homologación]
    B --> C[Matriz experimental física y máscara de ausencias]
    C --> D[Seleccionar una serie intracelular]
    D --> E[Identificar positivos, ausencias elegibles e identidad]
    E --> F[Validación externa: 5 bloques por perturbación]
    F --> G[Entrenamiento externo]
    G --> H[Validación interna: 3 bloques]
    H --> I[Logaritmo y StandardScaler del entrenamiento]
    I --> J[Spearman, disponibilidad y paneles de atributos]
    J --> K[Mediana, KNN, OLS y BayesianRidge]
    K --> L[Predicciones internas y errores en mM]
    L --> M[Admisibilidad y comparación pareada]
    M --> N[Elegir jerarquías: original, menor MAE y margen 5 %]
    N --> O[Reajuste en entrenamiento externo]
    O --> P[Evaluar positivos ocultos del bloque externo]
    P --> Q[Resumen de los cinco bloques externos]
    E --> R[Repetir selección interna con 30 cultivos Ishii]
    R --> S[Reajuste definitivo y jerarquía final]
    S --> T{Ausencia autorizada y regla aplicable?}
    T -->|Sí| U[Imputar y registrar procedencia]
    T -->|No| V[Abstenerse y registrar motivo]
    U --> W{Método BayesianRidge?}
    W -->|Sí| X[Desviación nativa e intervalo 90 % en mM]
    W -->|No| Y[Predicción puntual sin intervalo nativo]
    E --> Z[Mann-Whitney U: comparabilidad de predictores]
    U --> AA[Soporte experimental por cultivo]
    X --> AB[Serie final y análisis pre / post]
    Y --> AB
    V --> AB
    Z --> AC[Informe, tablas y figuras]
    AA --> AC
    AB --> AC
    Q --> AC
```

El diagrama distingue dos procesos: la evaluación externa de la metodología y la aplicación definitiva a ausencias reales. Las mediciones externas ocultadas no intervienen en la selección interna. Mann–Whitney U y los indicadores de soporte se utilizan como diagnósticos.

## 4. Preparación de datos y elegibilidad

### 4.1. Construcción de la matriz

[`ipre/matriz.py`](ipre/matriz.py) lee las bases SQLite, las mediciones complementarias y los archivos de auditoría. La clase `Base` reúne las matrices y los metadatos que consumen los demás módulos.

Se distinguen tres representaciones:

| Representación | Uso |
|---|---|
| Matriz original y trazabilidad | Conservar valores de origen, códigos de ausencia, unidades, hojas y ensayos. |
| Matriz física comparable (`base.fisica`) | Expresar concentraciones en mM y mantener otras variables en sus unidades experimentales. |
| Matriz transformada (`base.x`) | Preparar las variables para selección y entrenamiento. |

Las filas corresponden a cultivos y las columnas a series experimentales. La máscara permite distinguir una ausencia real de una variable no medida por diseño. Los ceros experimentales se conservan en la matriz física.

### 4.2. ¿Qué ausencias se pueden imputar?

La aplicación definitiva se limita a los 30 cultivos principales de Ishii. Se consideran candidatas las celdas con código `not_detected_unspecified`, siempre que la serie tenga concentraciones positivas observadas en la cohorte principal. Una identidad marcada como `requiere_revision` impide aplicar estimaciones.

No se imputan automáticamente las ausencias por diseño, las series ajenas al ensayo ni las mediciones que ya tienen un valor experimental registrado. Tampoco se asume que el código de no detección permite distinguir un valor bajo el límite instrumental de otros mecanismos de ausencia.

### 4.3. Transformaciones

Para concentraciones y abundancias positivas se utiliza el logaritmo natural:

$$l_i=\ln(C_i)$$

No se agregan pseudoconteos para forzar la transformación de ceros. Las tasas y los flujos conservan su signo. A continuación se estandarizan las variables que presentan variación en el entrenamiento:

$$z_i=\frac{l_i-\mu_{\mathrm{train}}}{s_{\mathrm{train}}}$$

`StandardScaler` calcula la media y escala exclusivamente con el conjunto de entrenamiento de cada partición. Las columnas constantes o vacías quedan sin escala utilizable. No se ajusta un escalador global para evaluar cultivos externos.

Las predicciones del objetivo regresan a mM mediante:

$$\widehat C_i=\exp(\mu_{\mathrm{train}}+s_{\mathrm{train}}\widehat z_i)$$

El centro obtenido al invertir una predicción en logaritmos es geométrico; no debe confundirse necesariamente con una media aritmética en mM. Todos los errores principales y las concentraciones finales se reportan en mM.

## 5. Selección de atributos mediante Spearman

La correlación de Spearman mide si dos variables tienden a aumentar o disminuir conjuntamente en sus rangos. No exige una relación lineal. Su coeficiente $\rho$ varía entre −1 y 1: valores positivos indican asociación monótona positiva, negativos indican asociación monótona inversa y valores cercanos a cero indican escasa asociación monótona.

Para cada par se utilizan únicamente los cultivos donde ambas variables tienen medición utilizable. Los empates reciben rangos promedio. El código calcula un coeficiente, un p-value bilateral aproximado, un valor q corregido por Benjamini–Hochberg y el número de pares disponibles. Estos p-values son exploratorios, especialmente con pocos pares.

El ranking utilizado por el modelo no depende únicamente de la magnitud de la correlación. Se utiliza el puntaje:

$$P_j=|\rho_j|\sqrt{n_j}\,d_j$$

Donde $n_j$ es el número de pares disponibles para el atributo $j$ en el cálculo y $d_j$ es su fracción de disponibilidad en los faltantes del entrenamiento (o en todo ese entrenamiento si no tiene faltantes). Un predictor muy correlacionado pero casi siempre ausente aporta poca utilidad práctica.

Para construir paneles se exigen al menos cuatro pares de Ishii, un coeficiente definido y disponibilidad positiva. Se excluyen la serie objetivo y sus duplicados o identidades incompatibles. Para agregar un segundo atributo se requieren al menos cuatro pares entre predictores y una correlación absoluta menor a 0,90 con los ya elegidos. Esta última regla reduce redundancia, pero no garantiza ausencia de colinealidad.

Spearman se recalcula dentro de cada entrenamiento. El ranking descriptivo exportado al inicio del estudio reúne las 42 filas y **no sustituye al ranking interno que alimenta el selector**.

### Paneles de atributos

| Código | Información incluida |
|---|---|
| C0 | Ningún predictor: mediana del objetivo. |
| C1 | Metabolitos. |
| C2 | Proteínas. |
| C3 | Flujos e intercambios. |
| C4 | ARNm. |
| C5 | Otras variables fisiológicas. |
| C6 | Metabolito y proteína. |
| C7 | Metabolito y flujo. |
| C8 | Metabolito y ARNm. |
| C9a | Metabolito, proteína y flujo. |
| C9b | Metabolito, ARNm y otra variable. |

Se prueban uno y dos atributos en los paneles de una familia, y un atributo por familia en los combinados. La metodología considera 61 configuraciones por fuente, incluidas las que no logran ajustarse o responder. No utiliza todas las variables simultáneamente.

## 6. Métodos de imputación

El proyecto conserva cuatro alternativas metodológicas. No existe un método impuesto para todos los metabolitos.

| Método | Implementación | ¿Usa atributos del candidato? | Incertidumbre nativa registrada |
|---|---|---|---|
| Mediana | `SimpleImputer(strategy="median")` | No | No disponible |
| KNN (k = 3 o 5) | `KNNImputer` | Sí | No disponible |
| Regresión lineal OLS | Mínimos cuadrados mediante NumPy | Sí | No disponible |
| Iterativo con BayesianRidge | `IterativeImputer(estimator=BayesianRidge())` | Sí | Sí |

### 6.1. Mediana

Es una sustitución general basada en las concentraciones positivas del objetivo disponibles en el entrenamiento. El cálculo se realiza en la escala transformada. Si hay un número par de valores, el punto invertido corresponde a la media geométrica de los dos valores centrales. Es útil como referencia y respaldo, pero no distingue fisiológicamente entre candidatos. Repetir un mismo valor puede reducir la variabilidad de una serie.

### 6.2. KNN (k vecinos más cercanos)

Identifica donantes cercanos al candidato según los atributos disponibles en la escala de entrenamiento. Usa la distancia euclidiana que admite ausencias (`nan_euclidean_distances`) y pesos uniformes. Se exigen al menos k donantes con objetivo medido y solapamiento finito en atributos. No se rellenan previamente los atributos del candidato.

Por ejemplo, para k = 3 se utilizan tres concentraciones donantes. Como el objetivo está transformado logarítmicamente y estandarizado, el promedio en esa escala equivale, al invertirlo, a la media geométrica de las concentraciones de los vecinos. Esta operación puede suavizar extremos y producir predicciones repetidas si varios candidatos comparten los mismos vecinos.

### 6.3. Regresión lineal OLS

Ajusta una relación lineal en la escala de entrenamiento:

$$\widehat z_y=\beta_0+\beta_1z_1+\cdots+\beta_pz_p$$

Utiliza donantes con objetivo y atributos completos. Requiere al menos $2p+2$ observaciones, variación, rango completo de la matriz de diseño y número de condición no superior a 30. Estos controles buscan evitar ajustes insuficientes o mal condicionados. Se guardan coeficientes, residuos y diagnósticos de ajuste. Su R² de entrenamiento no debe confundirse con el R² externo.

### 6.4. IterativeImputer con BayesianRidge

El ajuste utiliza donantes completos, variación y al menos $2p+2$ casos. Se conserva la inicialización por mediana, un máximo de diez iteraciones, tolerancia 0,001, semilla 42 y `sample_posterior=False`.

En la consulta solo se oculta el objetivo; los predictores deben ser mediciones completas. El estimador bayesiano ajustado para esa columna proporciona una predicción puntual reproducible y su desviación predictiva. No se generan imputaciones múltiples ni se reciclan estimaciones para rellenar otros atributos.

### 6.5. Configuraciones de fuentes de entrenamiento

- **A:** Ishii principal.
- **B:** Ishii principal más las condiciones estacionarias homologadas de Gerosa MMC2, cuando hay donantes compatibles.

Para probar si añadir MMC2 aporta información, el proyecto reajusta un control A usando el mismo panel, método y k que la configuración B. Así se reduce la confusión entre cambiar la fuente y cambiar simultáneamente de predictores. Los cultivos de evaluación siguen perteneciendo a Ishii.

## 7. Validación y métricas

### 7.1. Validación cruzada agrupada y anidada

El valor real de una ausencia genuina no está disponible. Para evaluar la capacidad de estimación se ocultan temporalmente concentraciones positivas conocidas y se compara la predicción con su valor experimental.

Se usa `GroupKFold` para impedir que una perturbación aparezca simultáneamente en entrenamiento y evaluación. Existen cinco bloques externos y, dentro de cada entrenamiento externo, tres bloques internos.

```mermaid
flowchart LR
    A[30 cultivos principales Ishii] --> B[5 bloques externos por perturbación]
    B --> C[Entrenamiento de un bloque]
    B --> D[Prueba externa reservada]
    C --> E[3 particiones internas]
    E --> F[Escalar, seleccionar atributos, ajustar y validar]
    F --> G[Elegir jerarquía con errores internos]
    G --> H[Reajustar con entrenamiento externo]
    H --> I[Predecir positivos ocultos]
    D --> I
    I --> J[Comparar con verdad experimental]
    J --> K[Repetir y reunir los 5 bloques]
```

La parte interna elige la metodología. La externa solo comprueba cómo funciona esa decisión ante perturbaciones no empleadas en la selección. Los candidatos de los distintos métodos se evalúan sobre las mismas mediciones ocultas; un método puede abstenerse donde otro responde. Por ello, se distinguen las comparaciones en celdas comunes del error de las celdas adicionales.

Una vez concluida la evaluación externa se repite la selección interna con los 30 cultivos principales, se reajusta la jerarquía y se aplica a las ausencias genuinas. El método final puede diferir de los elegidos en los bloques externos, ya que dispone de un conjunto de entrenamiento distinto.

### 7.2. Métricas

Sea $C_i$ el valor experimental oculto y $\widehat C_i$ la predicción. Las métricas de error se calculan sobre observaciones conocidas que recibieron una predicción.

| Métrica | Cálculo o definición | Interpretación |
|---|---|---|
| MAE (mM) | Promedio de $\lvert\widehat C_i-C_i\rvert$ | Magnitud media del error absoluto. Menor es mejor. |
| RMSE (mM) | Raíz del promedio de errores cuadrados | Penaliza con mayor intensidad errores grandes. |
| Sesgo (mM) | Promedio de $\widehat C_i-C_i$ | Positivo: sobreestimación promedio; negativo: subestimación. |
| R² externo | $1-\sum(\widehat C_i-C_i)^2/\sum(C_i-\overline C)^2$ | Compara el error cuadrático con la media de las verdades evaluadas; puede ser negativo. |
| MAE por grupo | Promedio de errores absolutos por perturbación | Permite estudiar el desempeño entre grupos. |
| SD del MAE entre grupos | Desviación estándar de los MAE por perturbación | Cuantifica la variabilidad del error entre perturbaciones. |
| Cobertura de validación | Positivos ocultos respondidos / positivos ocultos intentados | Indica capacidad de producir predicciones sobre valores conocidos. |
| Cobertura de imputación | Ausencias elegibles respondidas / ausencias elegibles | Indica cuántos faltantes reciben una estimación. |
| Cobertura de intervalo | Verdades dentro de ambos límites / intervalos evaluables | Solo se calcula cuando existe incertidumbre bayesiana y verdad conocida. |

La métrica principal del selector es MAE en mM. No debe confundirse cobertura de imputación con cobertura del intervalo, ni desviación predictiva con error observado.

## 8. Protocolo de decisión adaptativa

La decisión es específica para cada serie analítica y se basa en reglas explícitas, no en un puntaje ponderado arbitrario de MAE, incertidumbre y cobertura.

### 8.1. Admisibilidad

Antes de competir, una configuración debe contar con un objetivo que presente variación, predicciones válidas y errores internos en al menos dos perturbaciones y dos bloques. Además, se requiere responder al menos el 70 % de los positivos internos para configuraciones específicas y el 50 % para mediana.

La incorporación de MMC2 exige una ventaja pareada frente al control Ishii con el mismo panel y método: al menos diez mediciones comunes, una mejora promedio por perturbación superior a un error estándar del contraste y mejora en al menos dos bloques. Para los paneles ampliados con nuevas familias se utiliza una comparación incremental frente al panel base correspondiente, con al menos cuatro mediciones comunes y el mismo criterio de ventaja por grupos y bloques.

Estos criterios de ventaja son reglas operativas descriptivas del selector, no pruebas formales de significancia. El mínimo de dos perturbaciones se adoptó al retirar las restricciones de calibración empírica de la versión anterior; constituye un soporte mínimo, no una garantía de generalización.

### 8.2. Tres políticas de selección

| Política | Criterio |
|---|---|
| `original` | Versión adaptada del protocolo histórico. Los modelos específicos deben mostrar ventaja estable frente a la mediana. Entre configuraciones de error comparable se priorizan cobertura y sencillez. |
| `menor_mae` | Selecciona una referencia de menor MAE en un núcleo común de mediciones. La jerarquía no puede aumentar el error interno pareado respecto a esa referencia. |
| `tolerancia_5` | Admite alternativas con un MAE interno como máximo 5 % superior a la referencia, tanto en el núcleo común como en las celdas pareadas. Prioriza ampliar cobertura dentro de esa banda. |

El núcleo común se construye incorporando configuraciones por cobertura decreciente e identificador, conservando al menos dos perturbaciones y dos bloques internos. La referencia es la opción con menor MAE sobre ese núcleo; ante empate se consideran cobertura, número de atributos e identificador.

Para el protocolo del 5 %:

$$MAE_{\mathrm{alternativa}}\leq 1{,}05\; MAE_{\mathrm{referencia}}$$

Por ejemplo, si la referencia obtiene un MAE interno de 0,020 mM, una alternativa con 0,0208 mM estaría dentro de la banda de 0,021 mM, siempre que cumpla las restantes comparaciones pareadas y condiciones de admisibilidad. Si el MAE de referencia es cero o numéricamente despreciable, no se permite aumentar el error absoluto.

**El 5 % se refiere exclusivamente al MAE interno comparado. No es un margen de incertidumbre, una tolerancia de concentración ni una garantía sobre el error externo.**

### 8.3. Construcción y aplicación de una jerarquía

```mermaid
flowchart TD
    A[Configuraciones ajustadas en las particiones internas] --> B{Soporte, cobertura y ventajas exigidas?}
    B -->|No| C[Descartar configuración y registrar motivo]
    B -->|Sí| D[Comparar MAE sobre celdas comunes]
    D --> E{Dentro del margen de la política?}
    E -->|No| C
    E -->|Sí| F[Probar planes con principal y respaldos]
    F --> G{Plan completo respeta el margen?}
    G -->|No| C
    G -->|Sí| H[Priorizar cobertura específica y total]
    H --> I[Desempatar por error, estabilidad y sencillez]
    I --> J[Reajustar plan]
    J --> K{Primera opción puede responder?}
    K -->|Sí| L[Registrar predicción y método]
    K -->|No| M{Respaldo admisible puede responder?}
    M -->|Sí| L
    M -->|No| N[Abstención]
```

Las jerarquías pueden contener hasta dos configuraciones específicas y una mediana como respaldo final. Un respaldo debe haber respondido alguna medición interna que sus precedentes no pudieron estimar. Para las políticas de menor MAE y tolerancia del 5 %, el plan completo también debe respetar el margen; no basta con que cada componente lo cumpla individualmente.

Entre los planes admisibles se priorizan, en orden, más huecos internos respondidos específicamente, más huecos totales, más positivos ocultos respondidos específicamente y en total, menor MAE en el núcleo común, menor dispersión del MAE entre perturbaciones, estabilidad de atributos y sencillez. Se utilizan identificadores para resolver empates restantes. No se usan la desviación bayesiana ni el p-value de Mann–Whitney como criterios de exclusión.

En el reajuste definitivo se comprueba la disponibilidad de cada configuración. Si un componente falla, el plan reducido de menor MAE o tolerancia se vuelve a contrastar con las predicciones internas. En cada cultivo se utiliza la primera opción aplicable y se registra la procedencia. Si ninguna responde, el faltante permanece sin estimar.

## 9. Incertidumbre predictiva de BayesianRidge

### 9.1. Diferencia entre error e incertidumbre

El error se obtiene al comparar una predicción con una concentración conocida. En un hueco real esa concentración no está disponible. La incertidumbre predictiva, en cambio, expresa la dispersión que estima un modelo para una nueva respuesta dados sus atributos y supuestos.

La versión definitiva utiliza exclusivamente la incertidumbre nativa de scikit-learn. Se eliminó la construcción de radios empíricos a partir de errores históricos, la calibración adicional y las restricciones que dependían de esos intervalos. No se asigna una desviación artificial a KNN, OLS o mediana.

### 9.2. Implementación

En `ipre/referencias.py` se recupera el último estimador ajustado para la columna del objetivo desde `imputation_sequence_` del `IterativeImputer`. Se mantienen los atributos en el orden del ajuste:

```python
paso = next(
    p for p in reversed(modelo.imputation_sequence_)
    if p.feat_idx == 0
)
pred_z, sigma_z = paso.estimator.predict(
    q[:, paso.neighbor_feat_idx], return_std=True
)
```

La misma llamada proporciona el centro de la distribución predictiva y su desviación estándar. Una prueba automatizada coteja el resultado puntual con `IterativeImputer.transform()` para verificar que la incertidumbre pertenece al modelo que genera la estimación.

### 9.3. Representación del intervalo predictivo

Se utiliza un intervalo central nominal del 90 % de la distribución predictiva gaussiana en la escala de entrenamiento. No corresponde a un intervalo de confianza de los coeficientes ni a una garantía empírica de cobertura.

```python
from scipy.stats import norm

q = norm.ppf(0.95)  # Aproximadamente 1.645
sigma_log = escala_log * sigma_z
pred_mM = np.exp(media_log + escala_log * pred_z)
inferior_mM = np.exp(media_log + escala_log * (pred_z - q * sigma_z))
superior_mM = np.exp(media_log + escala_log * (pred_z + q * sigma_z))
```

Los límites son generalmente asimétricos en mM. La desviación se conserva en escala estandarizada y logarítmica; no se aplica la exponencial a la desviación como si fuera una concentración. Para los demás métodos se registran campos vacíos, no ceros.

En validación externa se comprueba si cada medición real queda entre los dos límites. Se informa la cantidad de intervalos evaluables, su cobertura y amplitud media. También se calcula una asociación descriptiva de Spearman entre la desviación en ln(mM) y el error absoluto en esa misma escala. **Los resultados no se utilizan para recalibrar los intervalos.**

## 10. Comparabilidad y soporte experimental

### 10.1. Mann–Whitney U: diagnóstico entre grupos

Una asociación de Spearman elevada no demuestra que los cultivos que requieren imputación estén representados por los donantes. Para estudiar esta cuestión se utiliza el test bilateral de Mann–Whitney U de SciPy.

Para cada predictor se forman dos grupos:

- **A:** cultivos con objetivo positivo observado y predictor medido.
- **B:** cultivos con ausencia elegible del objetivo y predictor medido.

Se comparan los valores experimentales del predictor en ambos grupos. Por ejemplo, para estimar fumarato a partir de CDP, se contrasta CDP entre cultivos con fumarato medido y cultivos sin fumarato. No se comparan concentraciones imputadas de fumarato.

El contraste principal se realiza dentro de Ishii. Cada perturbación aporta la mediana de sus mediciones del predictor. Las perturbaciones que tienen mediciones del predictor en ambos grupos se excluyen del contraste independiente y se registran; ello reduce el tamaño muestral efectivo. Cuando hay mediciones homologadas de Gerosa, se evalúa por separado un contraste auxiliar de donantes MMC2 frente a candidatos Ishii.

```python
from scipy.stats import mannwhitneyu

resultado = mannwhitneyu(a, b, alternative="two-sided", method="auto")
U = resultado.statistic
p = resultado.pvalue
```

La hipótesis nula sostiene que ambas distribuciones son iguales. La alternativa bilateral permite diferencias en cualquier dirección. Mann–Whitney no es, en general, un test exclusivo de diferencia de medianas: la interpretación como desplazamiento de localización requiere supuestos adicionales sobre las distribuciones.

Para muestras pequeñas con empates, cuando el grupo menor tiene menos de diez perturbaciones y existen como máximo 9.999 asignaciones, se utiliza la permutación exacta disponible en `scipy.stats.PermutationMethod`. En los demás casos se conserva `method="auto"`. No se emplea el procedimiento histórico de permutaciones estratificadas. Si existen menos de dos perturbaciones independientes en alguno de los grupos o el predictor es constante, se informa el motivo y el contraste no se calcula.

| Indicador | Interpretación |
|---|---|
| U | Estadístico de comparación de rangos referido al grupo A. |
| p-value | Evidencia contra la hipótesis nula bajo los supuestos del contraste. |
| q (`q_BH`) | p-value ajustado por Benjamini–Hochberg para los contrastes evaluables del mismo objetivo y contraste de fuentes. |
| $r_{rb}$ | Tamaño del efecto biserial por rangos, calculado como $2U/(n_A n_B)-1$. |
| $n_A$, $n_B$ | Cantidades de perturbaciones independientes después de excluir las mixtas. |
| Mediana e IQR | Resumen descriptivo de las medianas por perturbación en cada grupo. |

Un efecto biserial positivo indica que A tiende a tener valores mayores que B. Un q inferior a 0,05 identifica diferencias bajo el criterio exploratorio utilizado; un q elevado no demuestra equivalencia. Los tamaños muestrales pequeños limitan la potencia del test.

Mann–Whitney es un diagnóstico complementario. No se utiliza automáticamente para aprobar o rechazar una imputación ni para seleccionar un modelo. Tampoco establece si el objetivo se predice correctamente.

### 10.2. Soporte individual

La comparación grupal no indica necesariamente si un cultivo específico se encuentra dentro de la región observada por sus donantes. Por ello, en la aplicación definitiva se registra, por predictor utilizado:

- Valor experimental del candidato, número de donantes compatibles y atributos compartidos.
- Mínimo, máximo y percentiles 10 y 90 del predictor en los donantes compatibles.
- Indicadores de si el valor del candidato cae dentro del rango completo y del 80 % central.
- Para KNN, distancia al vecino k y solapamiento de atributos.

Para OLS y BayesianRidge se utilizan donantes completos; para KNN se admite solapamiento parcial conforme a sus reglas de ajuste. Estar dentro de los rangos marginales no garantiza que la combinación conjunta de atributos esté adecuadamente representada. Asimismo, estar fuera de un rango no implica que KNN produzca una concentración fuera del rango del objetivo: describe una consulta con soporte limitado en el espacio de predictores.

Se conservan estos diagnósticos como advertencias interpretativas y no como nuevas restricciones excluyentes.

## 11. Análisis pre y post imputación

Una vez obtenida la serie completada, se comparan sus propiedades estadísticas con las mediciones originales. Se distinguen cuatro escenarios sobre las mismas 30 filas:

1. Mediciones experimentales originales.
2. Mediciones originales más estimaciones específicas.
3. Mediciones originales más sustituciones generales mediante mediana.
4. Serie final con todas las estimaciones de la jerarquía.

Se registran recuentos, faltantes, media, mediana, varianza, desviación estándar, IQR, asimetría, extremos y valores fuera de las cercas de Tukey, en mM y escala logarítmica cuando corresponda. También se analiza la sensibilidad al omitir estimaciones fuera del rango observado del objetivo y el cambio de correlaciones de Spearman con predictores elegidos y atributos exploratorios, indicando los pares disponibles.

| Visualización | Cómo leerla |
|---|---|
| Distribución acumulada empírica (ECDF) | Proporción de concentraciones menores o iguales a cada valor. Curvas próximas sugieren distribuciones marginales similares. |
| Boxplots y media ± SD | Comparan tendencia central, rango intercuartílico y dispersión. La barra de SD es descriptiva, no incertidumbre predictiva. |
| Histograma pre/post | Muestra las frecuencias por intervalo antes y después de imputar; los recuentos aumentan al incorporar observaciones. |
| Concentraciones por cultivo | Distingue mediciones experimentales y estimaciones. El orden de la tabla no representa tiempo. |
| Histograma por procedencia | Separa las distribuciones de valores medidos e imputados, sin mezclarlas. |
| Recuento de faltantes | Muestra cuántos cultivos quedaron sin concentración. No mide la exactitud de las imputaciones. |

Estas seis visualizaciones se reúnen en `antes_y_despues.png`. Las distribuciones pre y post comparten observaciones, por lo que no se tratan como dos muestras independientes para aplicar Mann–Whitney U. Conservar la media, la mediana o la distribución marginal no demuestra que cada estimación sea correcta ni que se haya recuperado la variabilidad biológica no observada.

## 12. Resultados y conclusiones experimentales

Los siguientes resultados corresponden a la política `tolerancia_5` de la versión definitiva y al conjunto de seis metabolitos de comprobación. La aplicación definitiva y la validación externa tienen denominadores diferentes.

### 12.1. Aplicación a las ausencias reales

| Objetivo | Observadas | Faltantes | Estimaciones específicas | Medianas | Método aplicado a las ausencias | Predictores utilizados |
|---|---:|---:|---:|---:|---|---|
| Fumarato | 23 | 7 | 7 | 0 | KNN (k = 3) | CDP |
| PEP | 22 | 8 | 6 | 2 | KNN (k = 3) + mediana | Tasa de consumo de oxígeno |
| Succinato | 27 | 3 | 3 | 0 | Iterativo con BayesianRidge | TDP y TMP |
| AMP cíclico | 29 | 1 | 1 | 0 | OLS | NADP y señal de ion divalente de malonil-CoA |
| 2-oxoglutarato | 11 | 19 | 19 | 0 | KNN (k = 3) | Asparagina y glucosa-6-fosfato |
| NADH | 6 | 24 | 0 | 24 | Mediana | No aplica |
| **Total** | **118** | **62** | **36** | **26** | — | — |

Los 62 faltantes recibieron alguna estimación (100 % de cobertura). De estos, 36 (58,1 %) utilizan información específica del cultivo y 26 (41,9 %) son sustituciones generales. Solo tres imputaciones reales, todas de succinato, tienen incertidumbre predictiva nativa. Todas las estimaciones reales utilizaron donantes de Ishii; un respaldo KNN con MMC2 fue seleccionado para AMP cíclico, pero no llegó a intervenir en su única ausencia real.

### 12.2. Desempeño externo

| Objetivo | Positivos respondidos | MAE (mM) | RMSE (mM) | R² | Sesgo (mM) |
|---|---:|---:|---:|---:|---:|
| Fumarato | 23/23 | 0,02056 | 0,02516 | −0,399 | −0,00367 |
| PEP | 22/22 | 0,07265 | 0,08874 | −1,163 | +0,00938 |
| Succinato | 27/27 | 0,02252 | 0,03075 | −0,054 | −0,00179 |
| AMP cíclico | 29/29 | 0,00217 | 0,00278 | −0,045 | −0,00011 |
| 2-oxoglutarato | 11/11 | 0,01515 | 0,02223 | −0,147 | −0,00727 |
| NADH | 6/6 | 0,06432 | 0,06966 | −0,293 | +0,00329 |
| **Total** | **118/118** | — | — | — | — |

Los resultados externos evalúan la jerarquía seleccionada dentro de cada bloque, no un único modelo entrenado con los 30 cultivos. Los seis R² son negativos, es decir, el error cuadrático de las predicciones externas supera al de la media de las verdades evaluadas en cada serie. Esto limita la evidencia de calidad predictiva, aun cuando todos los positivos ocultos hayan recibido una estimación. El MAE absoluto tampoco permite ordenar directamente metabolitos de escalas distintas como si tuvieran igual variabilidad biológica.

### 12.3. Efecto de simplificar el tratamiento de la incertidumbre

Se compara con el [commit de referencia `fbd134e`](https://github.com/pedro1ani/Ipre/tree/fbd134e57fa292eb827dd73f489bf4d1de3d96ec), que utilizaba intervalos empíricos y restricciones de calibración en el selector.

| Indicador | Versión de referencia | Versión definitiva |
|---|---:|---:|
| Huecos reales completados | 11/62 (17,7 %) | 62/62 (100 %) |
| Estimaciones específicas | 11 | 36 |
| Sustituciones generales | 0 | 26 |
| Positivos ocultos respondidos | 82/118 | 118/118 |
| MAE conjunto sobre las mismas 82 mediciones (mM) | 0,01626 | 0,02079 |

El MAE sobre las mismas 82 mediciones aumentó aproximadamente un 27,9 %. PEP y 2-oxoglutarato habían quedado descartados para la imputación definitiva por restricciones de amplitud del intervalo; el mínimo anterior de nueve perturbaciones impedía las sustituciones de NADH. Al retirar esas restricciones se obtuvieron más estimaciones, pero también se admitieron casos con respaldo limitado. El resultado identifica un compromiso entre cobertura y precisión, no una mejora simultánea de ambas.

### 12.4. Efecto específico del margen del 5 %

Para aislar el efecto de la tolerancia se comparan las políticas actuales de menor MAE y tolerancia del 5 %:

| Objetivo | Cambio de MAE externo del 5 % frente a menor MAE | Huecos reales adicionales |
|---|---:|---:|
| Fumarato | −2,05 % | 0 |
| PEP | 0 % | 2 (medianas) |
| Succinato | 0 % | 0 |
| AMP cíclico | −6,48 % | 0 |
| 2-oxoglutarato | +10,95 % | 0 |
| NADH | 0 % | 0 |

Ambas políticas responden las mismas 118 mediciones externas. El margen añade dos sustituciones por mediana de PEP en la aplicación definitiva. La mayor parte del aumento de cobertura respecto a la versión anterior se explica por la eliminación de las restricciones empíricas, no por el margen del 5 %. El aumento externo de 10,95 % de 2-oxoglutarato no contradice la regla interna del 5 %: demuestra que dicho límite no garantiza el mismo comportamiento fuera del entrenamiento.

### 12.5. Incertidumbre bayesiana

Las tres estimaciones definitivas de succinato se obtuvieron mediante BayesianRidge, con TDP y TMP medidos en 26 donantes completos. Estas tres estimaciones incluyen desviación predictiva y límites nominales del 90 %.

En la validación externa de la jerarquía del 5 % se emitieron 18 intervalos:

| Objetivo | Intervalos externos | Verdades dentro | Cobertura observada |
|---|---:|---:|---:|
| Fumarato | 4 | 3 | 75 % |
| PEP | 8 | 6 | 75 % |
| AMP cíclico | 6 | 4 | 66,7 % |
| **Total** | **18** | **13** | **72,2 %** |

La cobertura observada es inferior al 90 % nominal. El número de intervalos evaluables es pequeño y la incertidumbre no se recalibra. En los cinco bloques externos de succinato se seleccionaron otros métodos; por tanto, la cobertura de la jerarquía externa no permite atribuir directamente una tasa de acierto a los tres intervalos definitivos de ese metabolito. Las configuraciones bayesianas fijas tienen evaluaciones propias en `comparacion_modelos.csv`.

La asociación descriptiva entre desviación predictiva y error absoluto logarítmico fue +0,60 para fumarato, −0,79 para PEP y +0,26 para AMP cíclico. Con cuatro a ocho observaciones por serie y signos distintos, estos resultados no permiten sostener una relación consistente.

### 12.6. Comparabilidad y soporte: ejemplos de interpretación

| Objetivo | Contrastes Ishii evaluables | q inferior a 0,05 |
|---|---:|---:|
| Fumarato | 299 | 0 |
| PEP | 324 | 0 |
| Succinato | 32 | 0 |
| AMP cíclico | 0 | 0 |
| 2-oxoglutarato | 741 | 0 |
| NADH | 479 | 6 |

Ningún predictor aplicado con contraste evaluable presentó un q inferior a 0,05. Los seis resultados de NADH corresponden a predictores exploratorios, no a atributos de su mediana final. Estos contrastes no establecen equivalencia ni una asociación general entre p-value y MAE.

- **Fumarato:** para CDP se obtuvieron 19 perturbaciones donantes y cuatro candidatas, excluyendo dos mixtas. U = 32, q = 0,899 y efecto biserial = −0,158. No se detectó una diferencia clara; la potencia es limitada.
- **Succinato:** TDP y TMP solo disponen de una perturbación candidata independiente para el contraste. Los tres cultivos están dentro de los rangos individuales de donantes, aunque dos quedan fuera del 80 % central de algún atributo.
- **AMP cíclico:** el único hueco real limita la posibilidad de realizar comparaciones independientes; no hay contrastes Ishii evaluables.
- **2-oxoglutarato:** los dos predictores utilizados presentan q = 1 y, aun así, 15 de 19 estimaciones emplean algún atributo fuera del rango de donantes compatibles. El test grupal y el diagnóstico individual responden preguntas distintas.

### 12.7. Efectos sobre la variabilidad

El caso de NADH muestra el efecto más evidente de la sustitución general: 24 de las 30 filas finales reciben una mediana calculada con seis observaciones. Su desviación estándar disminuye de 0,0671 a 0,0279 mM (aproximadamente 58,4 %). Esta reducción no demuestra que la variabilidad biológica sea menor; es una consecuencia de completar gran parte de la serie con un único valor.

En 2-oxoglutarato, las 19 estimaciones KNN mantienen aproximadamente la tendencia central de la serie, pero la desviación estándar pasa de 0,02177 a 0,01662 mM (disminución del 23,6 %). Las predicciones se concentran en rangos bajos e intermedios y pueden repetirse al compartir vecinos. Aunque la distribución marginal se conserve aproximadamente, no se puede recuperar ni verificar la variabilidad de las concentraciones realmente ausentes.

### 12.8. Aporte de información multiómica y fuentes adicionales

En los contrastes externos con soporte, una de dos configuraciones al añadir proteínas para succinato y tres de cuatro al añadir flujos para 2-oxoglutarato resultaron favorables según los criterios descriptivos del proyecto. Ninguna desplazó al panel de metabolitos en sus reajustes definitivos. Para las adiciones de ARNm no se encontró una ventaja estable en los casos evaluables; MMC2 presentó contrastes desfavorables y ninguno favorable según los criterios descriptivos en estos seis objetivos.

Estos resultados no implican que proteínas, flujos, ARNm o datos de Gerosa sean inútiles para predecir metabolitos. Indican que su incorporación no ofrece una mejora consistente con las series, muestras, métodos y condiciones evaluados. Para cada caso, las tablas de evidencia incremental identifican los comparadores y su soporte. El criterio descriptivo externo para clasificar evidencia incremental (diez pares, nueve perturbaciones y dos bloques) es distinto de los criterios internos del selector.

### 12.9. Síntesis de los aprendizajes

| Pregunta de investigación | Conclusión respaldada por el estudio |
|---|---|
| ¿Es posible completar la base de datos? | Sí, para los 62 huecos de comprobación; no todos corresponden a estimaciones específicas. |
| ¿Completar más equivale a predecir mejor? | No. La cobertura aumentó mientras el MAE pareado empeoró respecto de la versión anterior. |
| ¿Existe un método universalmente superior? | No se identificó uno entre los objetivos evaluados. La configuración final depende de la serie y los atributos disponibles. |
| ¿La incertidumbre nativa resuelve la confiabilidad de todas las estimaciones? | No. Solo está disponible cuando se usa BayesianRidge; su cobertura nominal no se alcanzó en los 18 intervalos externos de la jerarquía. |
| ¿Mann–Whitney demuestra comparabilidad? | No. Permite detectar diferencias distribucionales bajo sus supuestos, con potencia limitada y sin garantizar soporte individual. |
| ¿Se conservan todas las propiedades estadísticas? | No. NADH y 2-oxoglutarato ilustran reducciones de dispersión asociadas a la imputación. |
| ¿Añadir más familias o fuentes mejora siempre el resultado? | No se encontró una mejora consistente en el conjunto de comprobación. |

Los datos completos de las tres políticas se encuentran en [`resultados/comparacion_seis.csv`](resultados/comparacion_seis.csv). Los valores de este README están redondeados para facilitar su lectura.

## 13. Estructura del repositorio

```text
Ipre/
├── README.md                         # Introducción, resultados y guía de uso
├── METODO.md                         # Especificación técnica de la metodología
├── ANALISIS_GLOBAL.md                # Alcance, denominadores y datos para el informe
├── requirements.txt                  # Versiones de dependencias
├── .github/workflows/verificar.yml    # Verificación automatizada
├── .gitignore                        # Exclusiones del control de versiones
├── data/
│   ├── concentraciones_mM.db         # Base SQLite de concentraciones comparables
│   └── factor_evidence.txt           # Evidencia del factor de conversión de Gerosa
├── sources/                          # Fuentes experimentales y documentación
│   ├── ecoli_auditada_v3.db           # Base auditada de datos originales
│   ├── ishii.xlsx
│   ├── mmc2.xlsx
│   ├── mmc3.xlsx
│   ├── mmc4.xlsx
│   ├── Ishii_methods.pdf
│   └── Gerosa_methods.pdf
├── auditoria/
│   ├── README.md
│   ├── homologacion_maestra.csv
│   ├── metadatos.csv
│   └── inventario/
├── ipre/                             # Implementación del flujo metodológico
│   ├── __init__.py
│   ├── __main__.py
│   ├── matriz.py
│   ├── transformar.py
│   ├── asociaciones.py
│   ├── referencias.py
│   ├── regresiones.py
│   ├── estudio.py
│   ├── seleccion.py
│   ├── comparabilidad.py
│   ├── completar.py
│   ├── comparar_final.py
│   ├── informe_estudio.py
│   ├── figuras_diagnostico.py
│   ├── analisis_global.py
│   ├── vistas.py
│   ├── vistas_individuales.py
│   └── vistas_globales.py
├── notebooks/
│   ├── analisis.ipynb                # Decisión para una serie
│   └── analisis_global.ipynb         # Resultados y discusión de Ishii
├── resultados/
│   ├── comparacion_seis.csv          # Agregado versionado de seis objetivos
│   ├── global_ishii/                 # Exportación local del estudio global
│   └── figuras_informe/              # Figuras locales de los dos cuadernos
└── tests/                            # Pruebas automatizadas
```

Los resultados individuales en `resultados/objetivos/` y las matrices opcionales en `resultados/preparacion/` se generan durante la ejecución local. No forman parte de los datos originales ni del agregado público versionado.

### 13.1. Función de los módulos Python

| Archivo | Responsabilidad | Información que produce o transmite |
|---|---|---|
| [`__init__.py`](ipre/__init__.py) | Inicialización del paquete. | Permite importar `ipre`. |
| [`__main__.py`](ipre/__main__.py) | Orquestación y entrada de terminal. | Resuelve objetivos, ejecuta el estudio, exporta resultados, genera figuras e informe. |
| [`matriz.py`](ipre/matriz.py) | Integración de fuentes y resolución de identidades. | Matrices, metadatos, familias, homologaciones y trazabilidad. |
| [`transformar.py`](ipre/transformar.py) | Transformaciones numéricas. | Logaritmos, escaladores de entrenamiento, retorno a mM e intervalos nativos. |
| [`asociaciones.py`](ipre/asociaciones.py) | Asociación y construcción de paneles. | Spearman, p, q, pares, disponibilidad, puntaje y combinaciones de atributos. |
| [`referencias.py`](ipre/referencias.py) | Ejecución de los métodos candidatos. | Predicciones de mediana, KNN, OLS e iterativo; desviación bayesiana y soporte KNN. |
| [`regresiones.py`](ipre/regresiones.py) | Ajuste OLS y comprobaciones numéricas. | Coeficientes, residuos, condición, R² de ajuste y predicciones. |
| [`estudio.py`](ipre/estudio.py) | Definición de configuraciones y validación agrupada. | Particiones, ajustes, predicciones externas, diagnósticos y controles de fuente. |
| [`seleccion.py`](ipre/seleccion.py) | Decisión metodológica. | Admisibilidad, comparación pareada, referencia, margen, jerarquías y aplicación ordenada. |
| [`comparabilidad.py`](ipre/comparabilidad.py) | Diagnóstico entre poblaciones experimentales. | Mann–Whitney U, q, efecto biserial, recuentos y grupos mixtos. |
| [`completar.py`](ipre/completar.py) | Aplicación definitiva por cultivo. | Concentración final, método, atributos, fuente, soporte, incertidumbre y motivos de abstención. |
| [`comparar_final.py`](ipre/comparar_final.py) | Evaluación descriptiva de la serie completada. | Estadísticas, cambios de distribución y correlaciones pre/post. |
| [`informe_estudio.py`](ipre/informe_estudio.py) | Evaluación y presentación de resultados. | Métricas, comparaciones de protocolos y fuentes, evidencia incremental, figuras e informe. |
| [`figuras_diagnostico.py`](ipre/figuras_diagnostico.py) | Visualización de diagnósticos complementarios. | Comparabilidad, incertidumbre individual, incertidumbre frente al error y soporte por cultivo. |
| [`analisis_global.py`](ipre/analisis_global.py) | Inventario y validación del conjunto completo. | CSV de aplicación, pares externos y resúmenes de sensibilidad. |
| [`vistas_individuales.py`](ipre/vistas_individuales.py) y [`vistas_globales.py`](ipre/vistas_globales.py) | Tablas, figuras y lectura científica de cada cuaderno. | La primera vista llama al protocolo existente y la segunda consume exportaciones. |
| [`vistas.py`](ipre/vistas.py) | Presentación compartida. | Formato numérico, paleta y exportación de figuras. |

El punto de entrada `python -m ipre` ejecuta el estudio individual. `python -m ipre.analisis_global` genera el conjunto de resultados que lee el cuaderno global.

### 13.2. Fuentes, auditoría y pruebas

| Archivo o directorio | Finalidad |
|---|---|
| `sources/ishii.xlsx`, `sources/mmc2.xlsx` | Mediciones de referencia de Ishii y Gerosa estacionario. |
| `sources/mmc3.xlsx`, `sources/mmc4.xlsx` | Series dinámicas y anotaciones conservadas como referencia. |
| `sources/*_methods.pdf` | Descripción de procedimientos experimentales de los estudios originales. |
| `auditoria/homologacion_maestra.csv` | Correspondencias documentadas por serie y ensayo. |
| `auditoria/metadatos.csv` | Identificación de cultivos, condiciones y grupos experimentales. |
| `auditoria/inventario/` | Recuentos, disponibilidad de series, tablas SQL y diagnóstico de inventario. |
| `tests/test_integracion.py` | Integridad de fuentes SQLite, homologación, máscaras y unidades. |
| `tests/test_estudio.py` | Particiones, ausencia de fuga del objetivo, asociaciones y soporte del ajuste. |
| `tests/test_protocolo.py` | Flujo integral, seis perfiles de comprobación, abstenciones y comparación con la referencia. |
| `tests/test_tolerancia.py` | Límite del 5 %, comparaciones pareadas, cobertura y jerarquías de respaldo. |
| `tests/test_incertidumbre.py` | Correspondencia con el estimador de scikit-learn y transformación de intervalos. |
| `tests/test_comparabilidad.py` | Cotejo con SciPy, empates, efecto biserial, corrección BH y perturbaciones mixtas. |
| `tests/test_soporte.py` | Donantes compatibles y atributos compartidos. |
| `tests/test_completar.py` | Aplicación, abstenciones, conservación de observaciones y sensibilidad. |

## 14. Archivos de resultados y visualizaciones

Cada objetivo genera un directorio propio. Por ejemplo, `comun:akg` corresponde a `resultados/objetivos/comun__akg/`. Los archivos se regeneran al ejecutar el estudio. No deben utilizarse resultados de una ejecución antigua como evidencia de una versión nueva sin volver a ejecutar el flujo.

| Pregunta | Archivo | Contenido principal |
|---|---|---|
| ¿Qué observaciones existen? | `caracterizacion.csv` | Estadísticos y disponibilidad por cohorte. |
| ¿Qué falta en cada cultivo? | `disponibilidad.csv` | Procedencia, códigos originales, mediciones y elegibilidad. |
| ¿Qué familias tienen datos? | `disponibilidad_atributos.csv` | Disponibilidad y soporte por familia. |
| ¿Qué atributos se asocian al objetivo? | `spearman.csv` | Ranking exploratorio, ρ, p, q, pares y motivos de elegibilidad. |
| ¿Son comparables los grupos? | `mannwhitney.csv` | Contrastes, tamaño efectivo, U, p, q, efecto y motivos de no evaluabilidad. |
| ¿Cómo se hicieron los bloques? | `particiones.csv` | Asignación de muestras a particiones internas y externas. |
| ¿Qué atributos se ajustaron? | `ajustes_y_predictores.csv.gz` | Configuraciones, atributos, escalas y diagnósticos de ajuste por bloque. |
| ¿Por qué se eligió el método? | `seleccion_interna_final.csv` | Admisibilidad, MAE pareados, margen, orden y motivos de descarte. |
| ¿Qué se seleccionó en cada bloque? | `seleccion_por_bloque.csv` | Evaluación interna y decisiones por bloque externo. |
| ¿Cuántas opciones incumplen cada criterio? | `restricciones.csv` | Recuento de criterios evaluables y descartes. |
| ¿Qué predijo la jerarquía del 5 %? | `validacion.csv` | Positivos ocultos, predicciones, errores, desviaciones y límites cuando corresponden. |
| ¿Qué ocurrió con las tres políticas? | `validacion_protocolos.csv` | Predicciones externas por política. |
| ¿Qué predijo cada configuración fija? | `predicciones_configuraciones.csv.gz` | Evaluación externa de candidatos y controles. |
| ¿Cuál tuvo mejor desempeño? | `comparacion_modelos.csv` | Métricas de la jerarquía y de configuraciones individuales. |
| ¿Qué aporta cada fuente? | `comparacion_fuentes.csv` | Comparaciones pareadas de A y B con control del panel. |
| ¿Qué aporta una familia de atributos? | `comparacion_atributos.csv` | Comparaciones entre paneles y sus controles. |
| ¿Es estable el desempeño? | `estabilidad_validacion.csv`, `estabilidad_coeficientes.csv` | Desempeño por condición y estabilidad de coeficientes cuando corresponde. |
| ¿Cuánto aporta información adicional? | `evidencia_incremental.csv` | Resumen e interpretación del aporte por fuente y familia. |
| ¿Qué efecto tiene el margen del 5 %? | `comparacion_protocolos.csv`, `efecto_tolerancia.csv` | Resultados comparados, errores sobre pares y cobertura incremental. |
| ¿Cuál es el plan definitivo? | `metodologia_seleccionada.json` | Identidad, reglas, jerarquía, métricas, diagnósticos, versiones y firmas de entradas. |
| ¿Qué se imputó? | `imputaciones.csv` | Estimaciones, procedencia, predictores, soporte e incertidumbre disponible. |
| ¿Qué no se completó? | `abstenciones.csv` | Cultivos y motivos por los cuales no se aplicó una estimación. |
| ¿Cuál es la serie final? | `serie_final.csv` | Mediciones originales, estimaciones, estado y trazabilidad por cultivo. |
| ¿Qué habría ocurrido con las otras políticas? | `aplicacion_protocolos.csv` | Aplicación definitiva comparada por política. |
| ¿Cómo cambió la serie? | `estadisticas_pre_post.csv`, `cambios_pre_post.csv` | Resumen descriptivo y diferencias por escenario y escala. |
| ¿Cómo cambiaron las asociaciones? | `correlaciones_pre_post.csv` | Spearman antes y después con número de pares. |
| ¿Dónde está la interpretación del objetivo? | `informe.md` | Informe generado automáticamente con metodología, resultados y advertencias. |

### 14.1. Cómo leer una fila de imputación

| Campo | Significado |
|---|---|
| `observado_mM` | Concentración experimental original, si existe. |
| `pred_mM` | Valor estimado por la configuración aplicada. |
| `final_mM` | Concentración original conservada o estimación para un hueco autorizado. |
| `estado` | `experimental`, `estimacion_especifica`, `sustitucion_general` o `abstencion`. |
| `configuracion` | Identificador fuente/panel/método/número de atributos, con k en KNN. |
| `atributos` | Identificadores de predictores utilizados. |
| `fuente_entrenamiento`, `n_entrenamiento` | Fuente y recuento de donantes del ajuste. |
| `sigma_z`, `sigma_log` | Desviaciones predictivas nativas de BayesianRidge, en sus escalas respectivas. |
| `inferior_mM`, `superior_mM`, `amplitud_mM` | Límites y ancho del intervalo predictivo bayesiano nominal del 90 %. |
| `n_fuera_rango`, `n_fuera_q10_q90` | Número de atributos utilizados fuera del rango completo o central de donantes compatibles. |
| `motivo`, `advertencia`, `intentos` | Justificación, advertencias y trazabilidad de las opciones probadas. |

Un identificador como `A/C1/knn/2/k3` significa entrenamiento Ishii, panel de metabolitos, KNN con dos atributos y tres vecinos. Los campos de incertidumbre vacíos de KNN, OLS o mediana indican que no se dispone de incertidumbre nativa registrada, no que el valor sea exacto.

### 14.2. Figuras generadas

| Figura | Uso |
|---|---|
| `serie_y_asociaciones.png` | Disponibilidad, distribución original y asociaciones exploratorias. |
| `error_y_cobertura.png` | Comparación del error y cobertura de las configuraciones, núcleo común y margen. |
| `aporte_incremental.png` | Evidencia sobre la incorporación de fuentes y familias de atributos. |
| `validacion_e_imputacion.png` | Resumen de evaluación e imputación por cultivo. |
| `antes_y_despues.png` | Distribuciones, boxplots, concentraciones y cobertura pre/post. |
| `comparabilidad_predictores.png` | Boxplots de medianas por perturbación y puntos por cultivo, con U, p y efecto biserial. |
| `incertidumbre_individual.png` | Estimaciones definitivas y límites predictivos cuando existe BayesianRidge. |
| `incertidumbre_y_error.png` | Relación descriptiva entre desviación predictiva y error logarítmico externo. |
| `soporte_experimental.png` | Posición de candidatos respecto del rango y percentiles de donantes compatibles. |

Las figuras diagnósticas se generan cuando existe información suficiente. En casos no evaluables el informe y el notebook indican el motivo. Por ejemplo, si la jerarquía externa no emite intervalos, puede mostrarse por separado una configuración bayesiana evaluada, sin atribuir sus resultados a la jerarquía.


## 15. Límites y cierre


### 11.1. Límites de interpretación

- **Tamaño muestral:** la cohorte principal contiene solo 30 cultivos. Algunos objetivos, como NADH, disponen de muy pocas concentraciones positivas.
- **Ausencias no aleatorias:** ocultar valores positivos conocidos es una comprobación útil, pero no necesariamente reproduce el mecanismo de las no detecciones reales. La verdad de los huecos genuinos permanece desconocida.
- **Diferencias entre fuentes:** la homologación, conversión de unidades y estandarización no corrigen por sí solas todas las diferencias entre Ishii y Gerosa.
- **Selección de atributos:** la asociación de Spearman no demuestra causalidad ni garantiza capacidad predictiva. Sus p-values exploratorios tienen limitaciones con pocos pares.
- **Desempeño externo:** los seis R² negativos y el aumento del MAE pareado limitan la evidencia de precisión. El margen interno del 5 % no controla el error externo.
- **Cobertura de imputación:** una serie completa puede contener numerosas sustituciones generales sin información específica del cultivo, como ocurre en NADH.
- **Incertidumbre:** los intervalos nativos se basan en los supuestos de BayesianRidge y no alcanzaron su cobertura nominal en la pequeña evaluación externa de la jerarquía. Otros métodos no tienen una desviación predictiva nativa registrada.
- **Comparabilidad y soporte:** la ausencia de significancia en Mann–Whitney no demuestra equivalencia; los rangos marginales no garantizan soporte conjunto. En 2-oxoglutarato existen numerosas consultas fuera de rangos individuales.
- **Variabilidad:** completar una serie mediante promedios de vecinos o medianas puede atenuar extremos y reducir la dispersión. El análisis pre/post no verifica las concentraciones verdaderas ausentes.
- **Alcance:** las conclusiones cuantitativas se restringen a los seis objetivos estudiados, sus configuraciones y las fuentes disponibles. No se extrapolan automáticamente al catálogo completo.

### 15.2. Conclusión 

El trabajo establece una metodología reproducible para estudiar la imputación de concentraciones intracelulares a partir de datos experimentales integrados. Permite identificar variables asociadas, comparar métodos y fuentes, comprobar el desempeño fuera de las perturbaciones de ajuste, estimar incertidumbre cuando el modelo la proporciona y documentar el soporte y la procedencia de cada predicción.

En los seis objetivos de comprobación, la versión definitiva completó 62 ausencias, incluyendo 36 estimaciones específicas y 26 sustituciones generales. Este aumento de cobertura respecto a la versión de referencia se acompañó de un incremento del error sobre las mismas mediciones externas. El análisis de NADH, 2-oxoglutarato y PEP evidencia que ampliar la disponibilidad de datos puede afectar la variabilidad, el respaldo experimental y la precisión de las estimaciones.

El aporte principal del proyecto no consiste en demostrar una reconstrucción exacta de todos los metabolitos, sino en proporcionar un procedimiento transparente para **distinguir qué puede estimarse, con qué datos, mediante qué metodología y bajo qué limitaciones**. Los resultados negativos o no concluyentes son parte del cierre de la investigación. La versión actual constituye el alcance metodológico final del IPre; las limitaciones se documentan como hallazgos, no como funcionalidades pendientes de implementar.

## 16. Referencias

### Fuentes experimentales

- Ishii: mediciones y metodología experimental disponibles en [`sources/ishii.xlsx`](sources/ishii.xlsx) y [`sources/Ishii_methods.pdf`](sources/Ishii_methods.pdf).
- Gerosa: datos estacionarios MMC2, dinámicos MMC3 y anotaciones MMC4 disponibles en [`sources/`](sources/), junto con [`sources/Gerosa_methods.pdf`](sources/Gerosa_methods.pdf).
- [Auditoría de fuentes y homologación](auditoria/README.md).

### Documentación técnica de las herramientas

- scikit-learn: [`StandardScaler`](https://scikit-learn.org/stable/modules/generated/sklearn.preprocessing.StandardScaler.html), [`SimpleImputer`](https://scikit-learn.org/stable/modules/generated/sklearn.impute.SimpleImputer.html), [`KNNImputer`](https://scikit-learn.org/stable/modules/generated/sklearn.impute.KNNImputer.html), [`nan_euclidean_distances`](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.pairwise.nan_euclidean_distances.html), [`IterativeImputer`](https://scikit-learn.org/stable/modules/generated/sklearn.impute.IterativeImputer.html), [`BayesianRidge`](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.BayesianRidge.html), [`GroupKFold`](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.GroupKFold.html).
- SciPy: [`spearmanr`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html) (referencia conceptual; el código calcula rangos por intersección), [`mannwhitneyu`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html), [`PermutationMethod`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.PermutationMethod.html), [`false_discovery_control`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html), [`norm`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.norm.html).
- NumPy: [`numpy.linalg.lstsq`](https://numpy.org/doc/stable/reference/generated/numpy.linalg.lstsq.html).
- [Especificación metodológica y verificación por bloques](METODO.md).
- [Comparación agregada de resultados](resultados/comparacion_seis.csv).
