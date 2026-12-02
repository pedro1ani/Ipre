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

Una opción específica debe responder en ≥70 % de los positivos internos, tener cobertura interna de intervalos por exclusión ≥90 % y radio ≤2 IQR del objetivo en Ishii de entrenamiento (IQR positivo). La mediana admite ≥50 % de respuestas con los mismos controles de intervalo. Se pide a una opción específica menor error que la mediana Ishii **en las mismas celdas**: ganancia media por perturbación mayor que un error estándar de esa diferencia y mejora en al menos dos bloques internos. Es un criterio de estabilidad, no un test de significancia. El modelo B debe, además, superar al control Ishii con las mismas columnas elegidas por B, el mismo método y k, con al menos diez celdas pareadas; ese control no compite como regla de Ishii. Añadir una familia a un panel mixto debe superar también a su panel base con el mismo método. Los umbrales son comunes a todos los objetivos.

Entre opciones específicas, la referencia es la de menor MAE medio por perturbación. Se consideran equivalentes las que quedan a un error estándar en comparación pareada con ella y comparten al menos nueve grupos. En esa banda se da prioridad a más respuestas, menos atributos, Ishii solo, estabilidad del panel (Jaccard entre particiones), método más simple y radio menor; el ID resuelve empates. Solo se agrega una segunda opción específica si respondió a huecos internos no cubiertos por la primera. Se añade a continuación, si es admisible, una mediana. Sin opciones, hay abstención.

La comparación externa incluye todas las opciones evaluables y una fila distinta para la **jerarquía elegida sin ver ese bloque**. Se informa MAE, RMSE, sesgo, R² con al menos tres observaciones y variación, error entre grupos, cobertura de predictores y de intervalos y amplitud. Se distingue el MAE por celda del promedio de MAE por perturbación. En los contrastes de fuentes se distinguen un panel elegido por cada fuente y el panel de B mantenido fijo; el control fijo responde qué cambia al añadir observaciones, condicionado a esos predictores. Para el aporte incremental de familias se conservan método, k y predictores de base y solo se comparan las celdas comunes. También se informa por separado el cambio de familia a igual número de atributos. **Error ausente por falta de predicciones no es error cero.**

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
