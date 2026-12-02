# Protocolo individual de selección e imputación

**Unidad de decisión:** una serie intracelular identificada por el usuario. Las filas independientes a través de los bloques son perturbaciones, no proteínas ni filas analíticas. Los duplicados nominales o contrapartes candidatas se muestran en el buscador para que el usuario elija una serie; solo las 20 correspondencias curadas comparten columna entre fuentes.

## Datos y transformaciones

Las concentraciones observadas se conservan en mM. Para entrenar se toma el logaritmo natural de concentraciones y abundancias estrictamente positivas, sin pseudoconteo. Un cero o negativo no se borra del original ni se convierte en candidato: queda sin log. Una no detección sin límite conocido no se reemplaza por cero. Flujos, intercambios y tasas conservan el signo. Se usa un escalador por columna ajustado en las filas del entrenamiento correspondiente. En B solo las series homologadas comparten escala entre estudios. Esto no corrige diferencias fisiológicas, de régimen ni instrumentales; su utilidad se comprueba con predicciones de Ishii fuera de grupo.

El centro predicho en mM es `exp(media_log + escala_log × pred_z)`. Es un centro en escala geométrica, no necesariamente la media aritmética condicional. La mediana se ajusta en escala transformada; con un número par de donantes, al invertir equivale a la media geométrica de los dos valores centrales. Solo se estima el objetivo. Los demás valores utilizados por los modelos son experimentales.

## Asociaciones y paneles

Se calculan rangos de Spearman **sobre la intersección medida de cada par**, con rangos promedio en los empates. Con menos de tres pares o sin variación no hay coeficiente. En el vector exploratorio se documentan p bilaterales aproximados (t con n−2 grados de libertad), q de Benjamini–Hochberg, el número de pares Ishii principales, WT adicionales y MMC2, y la disponibilidad en las no detecciones candidatas. Los p no son pruebas confirmatorias con muestras pequeñas o perturbaciones relacionadas. La escala positiva y el ln no cambian los rangos en las mismas filas. El vector exploratorio incluye las 42 filas; solo se calcula la fila del objetivo, nunca una matriz cuadrada global.

En cada entrenamiento se repite el cribado. Se exigen al menos cuatro pares Ishii (mínimo para una pendiente con el margen residual fijado), variación y disponibilidad. Se excluyen la propia serie y copias reconocibles por nombre o identidad documentada. El orden es `|rho| × √n_pares × disponibilidad` en los huecos del Ishii **de entrenamiento**; si no hay huecos allí, se usa la disponibilidad general de ese entrenamiento. Los coeficientes entre predictores se calculan bajo demanda: al menos cuatro pares y |rho| < 0,90. El primer predictor de cada familia es el mejor que cumple los controles. Para B se requiere además soporte del predictor y del objetivo en Gerosa, y al menos un donante MMC2 completo en el panel (para la mediana basta el objetivo). Los experimentos solo con proteínas Ishii no demuestran aporte de Gerosa.

| Código | Información considerada |
|---|---|
| C0 | Mediana, sin predictores |
| C1, C2, C3, C4, C5 | Metabolitos intra/extracelulares, proteínas, flujos/intercambios, ARNm u otras variables fisiológicas, respectivamente |
| C6, C7, C8 | Metabolito + proteína, flujo o transcrito, respectivamente |
| C9a, C9b | Metabolito + proteína + flujo; o metabolito + transcrito + otra variable |

Un panel de una sola familia prueba uno y dos atributos; las combinaciones prueban uno por familia. Tres atributos es el máximo por el tamaño de los bloques. Se contrastan 61 configuraciones por fuente, incluida la mediana; las que no se ajustan se registran. El cribado no equivale a elegir el modelo: decide la validación interna.

## Modelos y soporte por muestra

- **OLS:** regresión simple o múltiple en casos completos, con intercepto, al menos 2p+2 observaciones, rango completo y número de condición ≤30. La consulta requiere todos los atributos. Se registran intercepto y coeficientes en z, n, R² de ajuste, condición, residuos, asociación entre ajuste y residuo absoluto, y estabilidad de coeficientes por predictor entre bloques. El factor de retransformación del promedio de residuos exponenciados es diagnóstico y no altera el valor central.
- **KNNImputer:** distancias euclidianas con ausencias sobre atributos estandarizados y medidos; se comparan k=3 y 5, pesos uniformes. El donante tiene objetivo observado; debe compartir al menos un atributo con la consulta. Se requieren k donantes con distancia finita. Si no, la opción se abstiene antes de usar la sustitución automática de scikit-learn. Se guardan número de donantes, distancia al vecino k y solapamiento.
- **IterativeImputer con BayesianRidge:** solo donantes y consultas con covariables medidas; se oculta únicamente el objetivo. Así no se emplea una predicción de otra serie como entrada. Mínimo 2p+2 casos completos; inicialización por mediana, tope 10 iteraciones, tolerancia 0,001, semilla 42 y sin muestreo posterior. Se registran iteraciones y avisos de convergencia. La incertidumbre de salida se calibra con errores fuera de ajuste igual que para los demás métodos; no representa la posterior de Bayesian Ridge.
- **SimpleImputer con mediana:** usa solo valores observados del objetivo. Puede producir una sustitución general si pasa los criterios de calibración. Nunca se presenta como inferencia basada en el cultivo.

## Validación, calibración y elección de fuente

Se identifican cinco bloques externos de perturbaciones en 30 cultivos Ishii. Dentro de cada entrenamiento externo se usan tres bloques agrupados. Las verdades son exclusivamente concentraciones positivas originales de Ishii; se oculta una serie por cultivo sin alterar las demás ausencias. A usa solo Ishii; B añade las ocho condiciones auxiliares únicamente al entrenamiento cuando hay correspondencia y donantes compatibles. Los WT a otras diluciones no ajustan modelos. Un bloque sin positivos aporta cero eventos, no predicciones ficticias.

Para cada configuración se reúnen errores internos fuera del ajuste, los mismos grupos y máscaras para todas las opciones. Se calcula el radio empírico en mM tomando el máximo error absoluto de cada perturbación, ordenando los G máximos y eligiendo el elemento `ceil(0,90 × (G+1))` (desde 1). Si el elemento no existe no hay radio. Se comprueba además la cobertura interna dejando fuera el máximo del grupo al que pertenece la observación comprobada. Se necesitan al menos nueve grupos para el primer cálculo y al menos diez para esa comprobación. El intervalo final es `[máx(0, pred−radio), pred+radio]`; no se recorta la **predicción** al rango observado. La calibración y la elección usan las mismas predicciones internas: no es una garantía conformal independiente. La prueba externa mide cuántos intervalos contienen la verdad.

### Qué criterios se mantienen y cuál se estudia

| Criterio | Decisión y motivo |
|---|---|
| Soporte, grupos y particiones 5×3 | Se conservan: un error sin pares o contra muestras del ajuste no sirve para decidir. |
| Cobertura interna | ≥70 % de los positivos para modelos específicos; ≥50 % para mediana. Evita que una opción gane solo en dos o tres cultivos fáciles. |
| Incertidumbre | Cobertura interna por exclusión ≥90 %, radio ≤2 IQR positivos del Ishii de entrenamiento. Un modelo puede fallar aquí aunque tenga buen MAE. |
| Superar a la mediana por más de un error estándar y en ≥2 bloques internos | El protocolo original exige ambos indicadores. En las dos políticas nuevas se sustituye **ese filtro de superioridad** por la comparación directa con el mejor admisible; la mediana también compite si está calibrada. Se preservan el MAE pareado frente a mediana y la estabilidad por grupos para el diagnóstico. |
| Añadir MMC2 o una familia | Se mantiene la evidencia incremental: superar al control correspondiente en comparaciones pareadas, ganancia media por grupo >1 SE y al menos dos bloques internos favorables. Para B, al menos 10 celdas con el mismo método y los mismos predictores. Si no hay datos comparables, no se demuestra perjuicio. |
| Jerarquía | Máximo dos opciones específicas más una mediana al final, o solo mediana. Un respaldo debe haber predicho alguna medición interna que las opciones anteriores no cubrían. |

`restricciones.csv` cuenta cada control por separado (pueden solaparse). `seleccion_interna_final.csv` registra el primer motivo de rechazo, las métricas y el orden en las tres reglas. El umbral del 5 % no se aplica retrospectivamente para rescatar un objetivo sin soporte.

### Tres reglas en idénticos entrenamientos

1. **Original.** Reproduce la regla del [control experimental](https://github.com/pedro1ani/Ipre/tree/012edb73d7e0512cc2145873e9ab4968b67eeca1): superioridad pareada frente a mediana, referencia por MAE medio por perturbación, banda de un error estándar y prioridad a cobertura. Se prueban la jerarquía y sus saltos por falta de soporte.
2. **Menor MAE.** Entre los modelos con los controles comunes se elige la referencia por MAE en mM sobre las mismas observaciones. No se permite incremento positivo.
3. **Tolerancia del 5 %.** Con los mismos modelos admisibles que en (2), se permiten alternativas cuyo MAE no supere 1,05 veces el de la referencia. Se comparan los planes completos, incluidos sus respaldos. Solo el contraste (3) frente a (2) aísla el margen.

**Cómo se identifica el mejor modelo cuando las coberturas difieren.** Se construye un núcleo de mediciones positivas sobre las que todas las opciones comparadas respondieron. Se incorporan las opciones por número de respuestas decreciente, con ID como desempate, sin mirar sus errores en ese paso. Si al incorporar una opción se pierden los mínimos de nueve perturbaciones y dos bloques internos, se marca como no comparable. La referencia minimiza el MAE por celda en ese núcleo; en empate, más respuestas, menor radio y menos atributos. Un modelo que solo responde fuera del núcleo no puede proclamarse el mejor.

Se comprueba el límite **dos veces**: sobre el núcleo y sobre todas las celdas comunes del candidato con la referencia. Por eso las opciones pueden tener distintos límites pareados en mM. Si el MAE de referencia es cero o ≤máx(10⁻¹² mM, 100 ε × mediana de |C|), el porcentaje no se interpreta y se exige que el error absoluto no aumente. Es un resguardo numérico, no un límite de detección. No se usa la SD de concentraciones para este cálculo.

**Cómo se elige un plan.** Las no detecciones autorizadas de los grupos de entrenamiento se consultan como filas internas fuera del ajuste; solo se registra si cada opción pudo responder. No se necesitan sus valores verdaderos ni se inspeccionan los huecos del grupo externo. Se comparan las jerarquías admisibles de hasta tres pasos: las específicas preceden a la mediana. Cada componente debe estar en la banda de la **misma** referencia y la combinación debe cumplir el límite al volver a comparar sus predicciones con esa referencia en celdas comunes. Si una rama no se puede reajustar, se vuelve a comprobar el plan reducido con las predicciones internas o se opta por la abstención.

Se maximiza primero el número de huecos reales internos con estimación **específica** y luego el total (incluyendo medianas). Se desempata con las respuestas internas específicas y totales, menor MAE en el núcleo común, menor radio medio, estabilidad por perturbación y de atributos, y complejidad. Las respuestas exclusivas de un método tienen su propio MAE cuando existe verdad; no se inventa una predicción para la alternativa que se abstuvo. El coste real de los huecos genuinos sigue siendo desconocido.

### Interpretación de resultados

Los tres protocolos usan exactamente las mismas verdades y ajustes externos. El MAE por celda, el MAE medio por perturbación, RMSE, sesgo, R² si hay variación, la fracción de respuestas y la cobertura y anchura de los intervalos describen cosas distintas. `efecto_tolerancia.csv` informa celdas comunes, adicionales y perdidas, el error en cada subconjunto, cambio de cobertura y de amplitud en intervalos comunes y ganancia real neta. La métrica de una jerarquía no es el promedio de los errores de sus métodos.

Para cada familia se muestran exclusivamente contrastes externos con predictores de base anidados; para Gerosa, con el panel y el método fijos. La descripción de evidencia pide ≥10 pares, ≥9 grupos y ≥2 bloques; se señala tendencia favorable o desfavorable si la diferencia media por grupo supera un SE en esa dirección y concuerda con la mayoría de los bloques. No es un contraste confirmatorio ni interviene en el ajuste. Se cuentan resultados favorables, desfavorables, mixtos o no concluyentes, y se ilustra el de mayor soporte, no el de mayor mejora.

La frontera de Pareto combina cobertura total y MAE sobre un núcleo idéntico; un gráfico aparte muestra los MAE sobre soportes diferentes. La tabla pre/post informa cambios absolutos y porcentuales en mM y ln, extremos, SD y asimetría para las tres estrategias. La variación porcentual es 100 × (post – pre) / pre, y queda indefinida si el denominador es cero o casi cero; en correlaciones debe preferirse Δρ. Los tres protocolos se aplican a copias de los mismos 30 cultivos. La similitud de distribuciones no es un criterio de exactitud.

## Aplicación y límites

```mermaid
flowchart TD
    A["Elegir una serie"] --> B["Seleccionar y calibrar en grupos internos"]
    B --> C["Evaluar la jerarquía en grupos externos"]
    B --> D["Repetir la selección interna en los 30 cultivos"]
    D --> E{"¿Ausencia autorizada e identidad admisible?"}
    E -->|No| F["Registrar motivo"]
    E -->|Sí| G{"¿Responde una opción validada?"}
    G -->|Específica| H["Estimar con mediciones del cultivo"]
    G -->|Mediana| I["Registrar sustitución general"]
    G -->|Ninguna| F
```

Para la ejecución definitiva se repite la selección interna con los 30 cultivos, sin usar los resultados externos para decidir. Si el reajuste no es posible se omite esa opción. Solo se aplican reglas a no detecciones autorizadas, con identidad admisible y medidas positivas de referencia en Ishii. Cada registro conserva cultivo, condición, fuente, ID y celda original; intentos y predictores medidos; o motivo de abstención. La serie original permanece intacta.

El informe distingue mediciones, estimaciones específicas y medianas. Las estadísticas antes/después se calculan para los mismos 30 cultivos en mM y en ln: n, faltantes, media, mediana, varianza, SD, IQR, asimetría, extremos y cercas de Tukey. Se verifican asociaciones con predictores. Se repite el resumen excluyendo, en una copia, solo estimaciones fuera del rango Ishii. El grupo externo informa sobre el **procedimiento**; no es una cohorte nueva para probar la regla final ni una validación en no detecciones reales.
