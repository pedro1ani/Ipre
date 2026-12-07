# Selección e imputación de una serie intracelular

## Datos y unidad de decisión

Cada ejecución corresponde a una serie analítica. Una molécula puede tener varias series, compartimentos, ensayos o corridas. El buscador muestra las alternativas y solo las 20 homologaciones documentadas comparten columna entre Ishii y MMC2. La unidad para separar cultivos relacionados es la perturbación experimental. Los errores y las imputaciones se registran por cultivo.

La matriz conserva la concentración en mM, el código de ausencia y la procedencia. Se modela el logaritmo natural de concentraciones y abundancias positivas, sin pseudoconteos. Flujos, intercambios y tasas conservan su signo. Los ceros experimentales se preservan en la matriz física. Se ajusta un `StandardScaler` por columna en las filas de entrenamiento. El ajuste externo usa 30 cultivos principales de Ishii repartidos en bloques. La fuente A entrena solo en Ishii. La B puede incorporar las ocho condiciones estacionarias MMC2 para objetivos homologados. Los cuatro WT a otras diluciones aportan descripción. La estandarización no corrige por sí sola diferencias fisiológicas o instrumentales entre estudios. [Matriz experimental](ipre/matriz.py) · [StandardScaler](https://scikit-learn.org/stable/modules/generated/sklearn.preprocessing.StandardScaler.html)

## Spearman y modelos candidatos

Spearman mide la asociación monótona en el orden de dos variables. Los rangos se calculan en la intersección de cultivos con ambas mediciones, promediando empates. Con menos de tres pares o sin variación se registra un coeficiente ausente. El vector exploratorio del objetivo cubre las 42 filas y muestra ρ, p bilateral aproximado, q de Benjamini–Hochberg, número de pares por fuente y disponibilidad en los huecos. El cribado que alimenta los modelos se recalcula dentro de cada entrenamiento.

Un predictor necesita al menos cuatro pares de Ishii, variación y disponibilidad. La serie objetivo y sus duplicados documentados quedan fuera del panel. El orden combina la magnitud de ρ, la raíz del número de pares y la fracción de cultivos con predictor disponible. La disponibilidad se mide en los faltantes de entrenamiento o en todo ese entrenamiento si carece de faltantes. Un segundo predictor necesita cuatro pares y |ρ| < 0,90 respecto de los ya elegidos. Para B debe existir al menos un donante MMC2 completo y con objetivo observado. Los p de Spearman con pocos pares son exploratorios. [Selección de atributos](ipre/asociaciones.py)

| Panel | Predictores |
|---|---|
| C0 | Mediana del objetivo |
| C1, C2, C3, C4, C5 | Metabolitos, proteínas, flujos/intercambios, ARNm u otras variables fisiológicas, respectivamente |
| C6, C7, C8 | Metabolito más proteína, flujo o ARNm, respectivamente |
| C9a, C9b | Metabolito, proteína y flujo, o metabolito, ARNm y otra variable |

Se prueban uno y dos atributos en paneles de una familia, y uno por familia en los combinados. Hay 61 configuraciones por fuente, incluidas las que se abstienen.

| Método | Datos y condiciones de ajuste | Salida |
|---|---|---|
| Mediana | `SimpleImputer` sobre el objetivo observado en escala de entrenamiento. Para un número par de casos, la inversión da la media geométrica de los dos valores centrales. | Sustitución general en mM |
| KNN | `KNNImputer` con 3 o 5 vecinos, pesos uniformes y distancias que admiten ausencias. Exige al menos k donantes con objetivo medido y solapamiento finito en atributos observados. | Estimación en mM, distancia al vecino k y solapamiento |
| OLS | Intercepto y casos completos, al menos 2p+2 observaciones para p atributos, rango completo y número de condición ≤30. Se registran coeficientes, residuos, R² de ajuste y estabilidad. | Estimación en mM |
| Iterativo con BayesianRidge | `IterativeImputer` en donantes completos con al menos 2p+2 casos, variación y atributos medidos en la consulta. Inicialización por mediana, hasta diez iteraciones, tolerancia 0,001, semilla 42 y `sample_posterior=False`. | Estimación en mM y distribución predictiva individual del modelo |

La entrada a todos los métodos proviene de la matriz experimental original. El iterativo recibe un único valor ausente por consulta, el objetivo. Los predictores de un cultivo nunca se rellenan con el resultado de otro modelo para producir su imputación. [Modelos](ipre/referencias.py) · [OLS](ipre/regresiones.py)

## Incertidumbre nativa y transformación a mM

La columna 0 del panel corresponde al objetivo. Se recupera el último paso para esa columna en `imputation_sequence_` y se entregan los atributos siguiendo `neighbor_feat_idx`. Son valores medidos y permanecen iguales durante la transformación iterativa. Una sola llamada a `paso.estimator.predict(X, return_std=True)` produce la media y la desviación predictivas individuales. Una prueba contrasta la media con `IterativeImputer.transform()` sobre el mismo ajuste, incluyendo columnas en distinto orden y consultas incompletas. El control de las configuraciones fijas compara además las predicciones externas con las de `fbd134e`. [BayesianRidge](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.BayesianRidge.html) · [IterativeImputer](https://scikit-learn.org/stable/modules/generated/sklearn.impute.IterativeImputer.html)

Sea `pred_z` el centro y `sigma_z` la desviación que entrega el estimador. `media_log` y `escala_log` son la media y la escala del objetivo guardadas por el escalador de ese entrenamiento. `q` es el percentil 95 de la normal estándar. Con estas definiciones, el intervalo central cubre el 90 % de la distribución predictiva gaussiana supuesta por el modelo.

```python
q = scipy.stats.norm.ppf(0.95)
sigma_log = escala_log * sigma_z
pred_mM = np.exp(media_log + escala_log * pred_z)
inferior_mM = np.exp(media_log + escala_log * (pred_z - q * sigma_z))
superior_mM = np.exp(media_log + escala_log * (pred_z + q * sigma_z))
amplitud_mM = superior_mM - inferior_mM
```

El centro en mM es geométrico. La exponencial de cada extremo da un intervalo generalmente asimétrico. Se conserva σ en z y en ln. Los campos de incertidumbre de KNN, mediana y OLS quedan vacíos. La ausencia de σ no afecta su admisibilidad. Para las 30 filas definitivas se registran también la fuente, los atributos y los donantes del ajuste. [Transformaciones](ipre/transformar.py)

| Cantidad | Numerador o cálculo | Casos a los que se refiere |
|---|---|---|
| Error absoluto | Valor absoluto de predicción menos concentración conocida | Positivos de Ishii ocultados y respondidos |
| Cobertura de imputación | Número con predicción dividido por número de intentos | Positivos ocultos en validación, o huecos elegibles en aplicación. Se informa cada denominador por separado |
| Desviación predictiva | Dispersión de la nueva respuesta que estima BayesianRidge dadas las mediciones del cultivo | Cada predicción bayesiana |
| Cobertura del intervalo | Mediciones que caen entre ambos límites divididas por intervalos externos evaluables | Celdas con verdad conocida y ambos límites |
| Asociación entre incertidumbre y error | Spearman descriptivo entre σ en ln y el error absoluto entre logaritmos | Misma configuración o jerarquía y mismas celdas con ambas cantidades |

La evaluación también informa amplitud media en mM. Una cobertura inferior al 90 % se reporta directamente. Las predicciones externas de distintas configuraciones pueden corresponder a un mismo cultivo. Por eso el gráfico de alternativas utiliza, por separado, una sola configuración elegida por número de predicciones bayesianas, perturbaciones, menor número de atributos e ID. El denominador de la jerarquía cuenta cada medición una vez.

## Comparabilidad entre cultivos y soporte individual

Para cada predictor de Ishii, A son los cultivos principales con objetivo positivo y predictor medido. B son cultivos con ausencia elegible, identidad admisible y predictor medido. Se contrastan los valores físicos observados del **predictor**. Cada perturbación aporta una mediana. Una perturbación con datos del predictor en A y B se excluye de ambos grupos. Se registran sus identificadores, las mediciones previas a la exclusión y los tamaños efectivos. Si alguna muestra tiene menos de dos perturbaciones independientes o el predictor es constante entre ambas, se informa el motivo y se dejan vacíos U y p. El contraste auxiliar, cuando hay mediciones homologadas en Gerosa, compara donantes MMC2 frente a candidatos Ishii por separado, conservando las condiciones de carbono de Gerosa como grupos.

Se usa `scipy.stats.mannwhitneyu(a, b, alternative="two-sided", method="auto")`. La hipótesis nula es que las dos distribuciones son iguales. Si hay empates, el grupo menor tiene menos de diez perturbaciones y hay como máximo 9.999 asignaciones posibles, se enumeran todas con `scipy.stats.PermutationMethod`; en los demás casos se sigue la selección automática de SciPy. El método queda registrado. Se ajustan con `false_discovery_control(method="bh")` los p evaluables de todos los predictores del **mismo objetivo y contraste de fuentes**. Las familias bioquímicas son etiquetas descriptivas dentro de esa familia de hipótesis. [Mann–Whitney U](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html) · [Benjamini–Hochberg](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html)

La correlación biserial vale `2 * U / (n_A * n_B) - 1`, con U referido a A y n calculado en perturbaciones independientes. Un signo positivo indica que A suele tener valores mayores. La tabla incluye mediana e IQR de las medianas por perturbación, en la unidad del predictor. Un p alto con pocas perturbaciones tiene capacidad limitada para distinguir diferencias. Un q bajo puede señalar un cambio distribucional, sin determinar el error del modelo. [Implementación](ipre/comparabilidad.py)

Por cada predictor usado se registra el valor medido del candidato, cuántos donantes compatibles lo midieron, mínimo, máximo, percentiles 10 y 90 y posición del candidato. KNN conserva el número con solapamiento, el máximo de atributos compartidos y la distancia al vecino k de su ajuste. OLS e iterativo usan donantes completos del panel. La mediana indica cuántos valores del objetivo se usaron. Los intentos previos que se abstuvieron también quedan trazados. Estar dentro de los rangos individuales no garantiza que la combinación multivariada esté representada. Ninguno de estos indicadores interviene automáticamente en la selección. [Aplicación por cultivo](ipre/completar.py)

## Validación y selección adaptativa

Se separan cinco bloques externos por perturbación. En cada entrenamiento externo se usan tres internos. Todos los métodos ven las mismas máscaras, positivas y experimentales. Escala, Spearman, panel, modelo y jerarquía se deciden sin consultar la evaluación externa. Los huecos autorizados del entrenamiento interno aportan únicamente información sobre la posibilidad de responder.

Para comparar opciones deben existir variación y errores en dos o más perturbaciones y dos bloques internos. Dos perturbaciones permiten estimar dispersión entre grupos. Dos bloques permiten comprobar repetición fuera del ajuste. Se conservan los mínimos de respuesta interna de 70 % de los positivos para modelos específicos y 50 % para mediana. El antiguo requisito de nueve grupos ligado al intervalo empírico se retiró de la selección. La comparación incremental de MMC2 mantiene el control A con **el mismo panel, método y k**, al menos diez mediciones comunes, ventaja promedio por perturbación superior a un error estándar y mejora en al menos dos bloques. Para añadir una familia se comprueba su ventaja frente al panel de base. El análisis descriptivo externo de adiciones exige diez pares, nueve perturbaciones y dos bloques para clasificar la evidencia de cada contraste. Ese criterio descriptivo queda fuera del selector.

Las tres políticas actuales son adaptaciones de las del commit de referencia. Comparten particiones y modelos.

1. **Original adaptada.** Las opciones específicas deben superar a la mediana en la comparación pareada por perturbación y mejorar en al menos dos bloques. Entre las equivalentes dentro de un error estándar se priorizan cobertura y sencillez.
2. **Menor MAE.** Se elige una referencia por MAE en un núcleo común de mediciones. Se incorporan opciones en orden de cobertura decreciente, luego ID, conservando al menos dos perturbaciones y dos bloques. A igualdad de MAE se prefieren más respuestas, menos atributos e ID. Se exige un incremento de error cero.
3. **Tolerancia del 5 %.** Se admiten alternativas con MAE menor o igual a 1,05 veces el de la referencia, tanto en el núcleo como en todas sus celdas comunes con la referencia. Si el MAE de referencia es cero o numéricamente despreciable se exige que el error absoluto no aumente.

Las jerarquías incluyen hasta dos opciones específicas y una mediana al final. Cada respaldo debe haber contestado alguna medición interna que las opciones anteriores dejaron sin predicción. La jerarquía completa debe satisfacer el margen sobre los mismos casos. Se prefieren más huecos internos con estimación específica, luego más huecos totales, más positivos respondidos, menor MAE en el núcleo, estabilidad y sencillez. En el reajuste, si falla un componente, se comprueba el plan reducido con predicciones internas. Se mantienen los motivos de abstención. [Elección](ipre/seleccion.py) · [Particiones y evaluación externa](ipre/estudio.py)

Tras comprobar la jerarquía fuera de grupo se repite la elección interna usando los 30 cultivos principales. Por eso el método usado en un hueco genuino puede diferir del que se eligió para ocultar un positivo del mismo metabolito. MAE, RMSE, R², sesgo y SD del MAE entre perturbaciones describen el desempeño externo. El error de una predicción adicional se informa aparte de la diferencia sobre mediciones comunes.

## Efecto sobre la serie y comprobación por bloques

La comparación usa las mismas 30 filas y separa originales, originales más estimaciones específicas, originales más sustituciones por mediana y la jerarquía completa. Una copia de sensibilidad omite únicamente estimaciones fuera del rango observado del objetivo. Si intervienen varios métodos específicos, se incluyen sus aportes por separado. Se registran número, faltantes, media, mediana, varianza, desviación estándar, IQR, asimetría, extremos y valores fuera de las cercas de Tukey, en mM y ln. Las correlaciones pre y post usan los predictores elegidos y hasta dos predictores exploratorios por familia con sus recuentos de pares. El solapamiento de las observaciones pre y post impide tratarlas como muestras independientes. [Estadísticas y correlaciones](ipre/comparar_final.py)

| Bloque | Archivos principales | Comprobación, resultado y límite de interpretación |
|---|---|---|
| 1. Predicción y desviación | `referencias.py`, `transformar.py`, `tests/test_incertidumbre.py` | Coincidencia con `transform()` y con la desviación del mismo estimador. Los límites se invierten con el escalador del entrenamiento y quedan ordenados y positivos. La cobertura nominal depende de los supuestos del modelo. |
| 2. Validación | `estudio.py`, `informe_estudio.py`, `tests/test_estudio.py` | Cambiar la verdad externa preserva ajustes, predicciones y desviaciones. La jerarquía del 5 % respondió 118/118 veces y emitió 18 intervalos comprobables. |
| 3. Mann–Whitney | `comparabilidad.py`, `tests/test_comparabilidad.py` | Se cotejan U, p y q con SciPy, el signo del efecto, empates, grupos mixtos y casos insuficientes. El AMP cíclico ilustra la falta de replicación en candidatos. |
| 4. Soporte por cultivo | `completar.py`, `tests/test_soporte.py` | Se verifican las mediciones compartidas y sus cuantiles con donantes parciales y completos. En 2-oxoglutarato se detectaron 15 extrapolaciones marginales entre 19 estimaciones. |
| 5. Decisión adaptativa | `seleccion.py`, `tests/test_tolerancia.py` | Se prueban el borde de 1,05, las celdas comunes, la independencia externa y el error conjunto de los respaldos. Las dos medianas adicionales de PEP aíslan el efecto del margen frente al 0 %. |
| 6. Serie pre y post | `comparar_final.py`, `tests/test_completar.py` | Las mediciones originales se conservan y cada escenario incluye solo sus estimaciones. La caída de SD en NADH muestra el efecto de repetir 24 medianas. |
| 7. Cuaderno individual e informe | `notebooks/analisis.ipynb`, `figuras_diagnostico.py`, `informe_estudio.py`, `__main__.py` | Un único objetivo genera tablas, figuras diagnósticas y un informe. Al ejecutar el ejemplo de succinato se muestran las tres imputaciones reales y el motivo de la ausencia de intervalos de la jerarquía externa. |
| 8. Reproducción y comparación | `tests/test_protocolo.py`, `tests/test_integracion.py`, `.github/workflows/verificar.yml` | Se comprueban seis perfiles, dos casos sin estimaciones, las firmas de las bases y la repetición del flujo. Al reconstruir `fbd134e` se cotejan todas las predicciones puntuales de configuración fija y se miden por separado los cambios de la jerarquía. |

Los resultados individuales, el resumen agregado, las restricciones que siguen activas y la interpretación de las diferencias se encuentran en el README y en el CSV de verificación. Las salidas locales del estudio guardan por cultivo las mediciones ocultas, imputaciones, atributos, incertidumbre, soporte y motivos de abstención. [Resultados y ejecución](README.md) · [Seis objetivos y tres políticas](resultados/comparacion_seis.csv)

## Lectura de la evaluación global

El cuaderno individual muestra el ajuste para el objetivo elegido. El global calcula tablas y figuras a partir de la exportación de Ishii. Para cada serie, la regla de tolerancia y la mediana fija de Ishii se comparan en los positivos ocultos que ambas pudieron responder. En el MAE micro cada par aporta el mismo peso. En el MAE macro se promedian los MAE de las series comparables. Las series sin pares permanecen en los recuentos de elegibilidad y cobertura. Los tramos de positivos se asignan después de ejecutar el protocolo.

La prioridad de aplicación identifica qué posición ocupaba la configuración que respondió en el reajuste final. La primera corresponde al método principal. Una prioridad posterior identifica un respaldo. Para el caso extremo de trietanolamina, el generador registra los rangos físicos de los predictores entre los donantes del mismo entrenamiento externo. El valor reservado del objetivo sirve para calcular el error de validación. Estas columnas describen el ajuste y permiten leer exportaciones anteriores con el alcance que admite su contenido. [Cuaderno individual](notebooks/analisis.ipynb) · [Cuaderno global](notebooks/analisis_global.ipynb) · [Resultados globales](ANALISIS_GLOBAL.md).
