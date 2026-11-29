# Cómo se decide si imputar una concentración

El proyecto estudia las concentraciones intracelulares de **135 metabolitos en 30 cultivos de Ishii**. Hay 3.402 concentraciones medidas en mM y 648 huecos. Para decidir si se puede completar un hueco, primero se intenta reconstruir mediciones conocidas en cultivos que el modelo no vio. Se compara el error, se mide en cuántas casillas responde y se verifica si los intervalos contienen esas mediciones.

**Resultado de aplicar la regla a Ishii:** 109 estimaciones usan datos medidos del cultivo, 50 son sustituciones por la mediana de otros cultivos y 489 quedan pendientes. Ninguna de las 159 concentraciones completadas dependió de proteínas. En la validación sí hubo ocasiones en las que se eligieron proteínas: la decisión cambia según el objetivo, los predictores disponibles y el entrenamiento. Las mediciones originales permanecen intactas.

![Efecto de añadir proteínas al panel seleccionado de metabolitos](aporte_proteinas.png)

## Qué se compara

| Configuración | Variables candidatas | Cómo se eligen |
| --- | --- | --- |
| M0 | Metabolitos | Todos los elegibles de Ishii; el propio objetivo se excluye. |
| M1 | Metabolitos | Hasta tres por asociación de Spearman ponderada. KNN3 con este panel reproduce el control metabólico. |
| M2 | Proteínas | Todas las que tienen soporte pareado con el objetivo; sin umbral de magnitud de correlación. |
| M3 | Proteínas | Hasta tres por asociación ponderada. |
| M4 | Metabolitos y proteínas | Reunión de los dos paneles elegibles sin ordenar por asociación. |
| M5 | Metabolitos y proteínas | Hasta tres de cada familia, elegidos por separado. |
| M6 | Los mismos que M5 | Mismo ajuste y predicción; se abstiene si la consulta no pasa el filtro de dominio. |

Cada configuración se prueba con KNN de tres vecinos, regresión lineal ordinaria, regresión bayesiana regularizada e imputación iterativa. Una mediana común sirve de referencia sin predictores. La comparación M5–M1 añade proteínas, M1–M0 y M3–M2 prueban selección, M6–M5 mide el coste en cobertura de la comprobación de dominio. En las casillas en que M5 y M6 responden el valor debe ser idéntico.

Solo se entrena con cultivos de Ishii. Para Gerosa se audita aparte el mismo mínimo de datos: hay ocho condiciones metabólicas (siete para entrenar si se aparta una) y no hay concentraciones proteicas directamente compatibles. Con el mínimo de diez no corresponde calcular un MAE de Gerosa entrenado por separado. La regla original del proyecto aparece como comparador histórico adicional y puede haber usado MMC2 u otros auxiliares en algunas filas; las ablaciones M0–M6 aíslan el aporte de las proteínas sin mezclar estudios.

## Entrenamiento sin usar la verdad oculta

Se conservan los cinco bloques externos por perturbación y los cinco por serie, y tres bloques internos para cada entrenamiento. Los grupos relacionados se excluyen juntos. La validación por patrones oculta simultáneamente el objetivo y varios de los cuatro metabolitos ancla. Se conservan también los patrones completos de la matriz cuando son verificables. En esta cohorte no hay un evento completo con todas las verdades necesarias; sí hay 2.201 eventos conjuntos de anclas por perturbación y 1.455 por serie. Un cultivo y un objetivo pueden aparecer bajo varios patrones.

Antes de entrenar se comprueban identidad, ausencia y variación. El objetivo necesita diez observaciones originales, cinco grupos y dos valores diferentes. Los candidatos metabólicos conservan los criterios de elegibilidad de la fase I (incluidos al menos dos compañeros con cinco pares). Para una proteína se exigen diez pares con el objetivo y cinco grupos con ambos medidos. La puntuación de selección es:

**valor absoluto de Spearman × número de cultivos con ambas mediciones / número de cultivos con el objetivo medido.**

Se calcula dentro de cada partición, usando las concentraciones medidas. El puntaje elige columnas, no calcula la concentración. La identidad bioquímica apoya la interpretación; no se requiere una reacción conocida para someter una proteína a validación. Ni el ranking ni las clasificaciones de la fase II calculadas sobre la cohorte completa intervienen en la validación externa.

| Método | Qué necesita para responder | Qué controla su complejidad |
| --- | --- | --- |
| Mediana | Suficientes mediciones del objetivo en el entrenamiento. | Un valor central; no describe la situación particular del cultivo. |
| KNN3 | Dos acompañantes medidos en común y tres donantes con objetivo observado. En paneles mixtos debe haber coincidencia en ambos bloques. | Tres vecinos. Se usa `KNNImputer` de scikit-learn y se impide su sustitución automática por la media sin donantes. |
| Lineal | Filas completas de todas las columnas en el ajuste y la consulta; al menos tres filas por predictor más una y matriz de rango completo. | Se abstiene si no puede distinguir los coeficientes. M2/M3 predicen directamente desde proteínas. |
| Bayesian Ridge | Proteínas del panel medidas y suficientes acompañantes visibles; en entrenamiento, solo donantes con objetivo medido. | Regularización, centrado y escalamiento de entrenamiento. Si faltan acompañantes metabólicos se usa su mediana del ajuste. Se guarda la desviación predictiva condicional en mM. |
| IterativeImputer | Casos con proteínas del panel medidas; las regresiones sucesivas pueden completar acompañantes metabólicos dentro de la cadena. | Tres rondas como máximo, tolerancia 0,01, hasta cinco vecinos de atributo por ecuación, mediana inicial y semilla fija. Se registran acompañantes efectivos por ronda y advertencias de convergencia. |

El escalamiento nunca usa los cultivos externos. Las concentraciones siguen en mM, las proteínas en mg/g de peso seco; no se usan logaritmos ni cocientes de Gerosa. En KNN mixto se divide cada columna estandarizada por la raíz del número de columnas de su familia. Con datos completos, la suma cuadrática se convierte en una media por familia; con faltantes se mide la contribución efectiva de las proteínas en los tres vecinos. Un control adicional usa idénticos donantes admisibles sin ponderar los bloques.

En el experimento principal ninguna concentración proteica estimada cuenta como observación. La sensibilidad separada oculta proteínas **medidas**, evalúa KNN en mg/g y contrasta, para la predicción del metabolito, M5/Bayes con y sin estimaciones proteicas auxiliares. No habilita métodos para los huecos reales.

## Regla para una casilla

1. **Apartar el grupo del cultivo.** Para cada hueco de Ishii se usan el entrenamiento y la regla del bloque externo de su perturbación; su grupo no aporta vecinos, medianas, escalas ni observaciones para elegir método. Las reglas marcadas `F` se reservan como referencia aprendida en toda la cohorte, no como prueba de rendimiento.
2. **Consultar lo aprendido en tres bloques internos.** Se prueba primero el perfil de metabolitos ancla visibles y luego la regla general de ese objetivo. A un modelo específico se le exige cobertura de al menos el 70 % de la mediana, ventaja en diez cultivos comunes y cinco grupos, mejora en dos bloques y mejora media superior a un error estándar entre grupos. Se compara con la mediana y, para alternativas al KNN de referencia, con KNN3; la opción con proteínas compara también contra el mismo método M1. Los finalistas se ordenan en la intersección de casillas comunes.
3. **Comprobar los atributos de esta consulta.** Las opciones de producción con proteínas utilizan el filtro M6. Cada proteína seleccionada debe estar medida y dentro del rango de sus pares de entrenamiento. Se rechaza el panel si la diferencia entre grupos con metabolito presente y ausente es grande: valor absoluto de biserial de rangos ≥ 0,50 con al menos tres perturbaciones independientes por lado. Se excluyen grupos mixtos. Un contraste con pocos grupos no certifica equivalencia. Por eso se exigen además validación predictiva y dominio numérico. Los modelos solo proteicos y los paneles mixtos sin este filtro permanecen como comparadores.
4. **Examinar la incertidumbre.** Para cada método y perfil se toma el máximo error absoluto interno de cada grupo. Con (G) grupos se usa el residuo de orden `ceil(0,90 × (G+1))`; se necesitan al menos nueve grupos. El intervalo va de la predicción menos ese radio (límite inferior mínimo cero) a la predicción más el radio. Para aceptar el valor, el radio debe ser como máximo dos IQR del objetivo en el entrenamiento y el IQR debe ser positivo. Es un criterio operativo; la selección y la calibración comparten validación interna, por lo que la cobertura que importa es la observada externamente.
5. **Aceptar, respaldar o abstenerse.** Si una alternativa falla, solo se prueba otra previamente habilitada. La mediana puede ser respaldo general si tuvo soporte interno, radio evaluable y mediana del error absoluto escalado por IQR ≤ 1. La salida registra el método elegido, las alternativas rechazadas y el motivo. Fuera de las ausencias originales autorizadas no se escribe una concentración. El cero experimental se preserva.

Bayesian Ridge entrega además un intervalo normal condicional del 90 % (predicción ± 1,645 desviaciones, con límite inferior cero). No es el intervalo empírico anterior ni la variación entre cultivos. Para métodos deterministas sin distribución propia se informa el intervalo por residuos cuando existe; no se inventa una desviación predictiva.

## Qué dicen las pruebas externas

| Prueba | Emitidas/intentos | MAE disponible (mM) | Aciertos entre intervalos emitidos (nominal: 90 %) |
| --- | ---: | ---: | ---: |
| Perturbación · un metabolito | 2.374 / 3.402 | 0,184 | 90,5 % |
| Patrones conjuntos de anclas · por perturbación | 928 / 2.201 | 0,070 | 89,1 % |
| Serie completa apartada · un metabolito | 2.014 / 3.402 | 0,354 | 81,0 % |
| Sensibilidad: serie y patrón conjuntos | 221 / 1.455 | 0,128 | 83,9 % |

La cobertura de imputación divide respuestas por intentos. La calibración calcula qué fracción de los intervalos emitidos contiene la medición; en patrones repetidos se promedia primero por cultivo y objetivo. Un MAE disponible menor entre diseños no prueba superioridad: cambia el conjunto de mediciones. Frente al KNN metabólico fijo, los intervalos de la diferencia de MAE por grupo incluyen cero en las tres pruebas principales. Frente a la regla histórica, la reducción pareada es clara por perturbación y en los patrones de perturbación; al apartar series es incierta. Los intervalos del modelo quedaron demasiado estrechos al cambiar de serie.

Añadir proteínas a tres metabolitos en KNN aumenta el MAE por medición común en 0,015 mM por perturbación y 0,013 mM por serie; los intervalos de las diferencias por grupo incluyen cero. Para Bayes y el iterativo el cambio varía con el diseño. Los paneles proteicos evaluados añaden algunas **casillas** enmascaradas sobre las que el KNN de referencia no respondía, sin abrir un **objetivo completo** sin ninguna predicción de referencia en las tres pruebas principales. No se recomienda añadir proteínas de forma automática. En 431 huecos reales faltó una alternativa validada y en otros 58 la incertidumbre o la escala impidieron aceptar el valor.

Las diferencias se comparan después de emparejar por partición y máscara exacta. Si se repite una concentración bajo distintos patrones, se promedian sus errores antes de dar peso a su perturbación. Para cada contraste se informan MAE de ambos brazos en casillas comunes, cambio por medición y por grupo, intervalo por remuestreo de perturbaciones (2.000 sorteos), p bilateral por cambios de signo de grupos (exacto con hasta 12 grupos; 4.095 sorteos con más), y BH dentro de cada familia. La simetría de las diferencias de grupo y la independencia entre perturbaciones son supuestos; las bandas condicionan en los entrenamientos ya calculados. Mann–Whitney se reserva para grupos independientes en la fase II.

## Ejecución y archivos

Desde la raíz del repositorio, con las versiones de `requirements.txt`:

```bash
python -m fase3 estudiar --procesos 4
python -m fase3 imputar --procesos 4
python -m unittest discover -s tests
```

`estudiar` reconstruye los datos, evalúa sin completar huecos y congela diseños, modelos, reglas, versiones y máscaras. Si ya existe la validación original en otra carpeta, se puede indicar `--control /ruta/a/salida_protocolo`; se comprueban todas las particiones, matrices pertinentes y la reproducción de KNN antes de usarla. Sin ese directorio se construye el control en el lugar de trabajo. `imputar` verifica las firmas antes de aplicar las reglas, genera figuras y escribe `IPre_Fase_III_resultados.zip`. Un solo comando, `python -m fase3 todo`, ejecuta ambas etapas en orden. `IPRE_DETALLE` cambia el directorio de trabajo, que por defecto es `salida_protocolo/`. Las bases SQL se mantienen como fuentes de lectura.

| Archivo en la carpeta de resultados o en el ZIP | Para qué sirve |
| --- | --- |
| `final_model_comparison.csv`, `final_metabolite_metrics.csv` | Cobertura, MAE, RMSE y sesgo en mM, MAE/IQR de entrenamiento, variación entre grupos, calibración y amplitud. Micro da un voto a cada concentración; macro da un voto a cada metabolito. |
| `ablation_paired.csv`, `ablation_by_metabolite.csv` | Aporte de cada componente sobre las mismas mediciones y diferencia de cobertura. |
| `atributos_por_entrenamiento.csv.gz`, `feature_selection_stability.csv.gz` | Panel por objetivo y partición, ecuaciones iterativas y frecuencia de elección en las cinco particiones de cada diseño. |
| `external_predictions.csv.gz`, `incertidumbre_bayes_pareada.csv` | Predicción y verdad externa por máscara; incertidumbre bayesiana y empírica en los mismos eventos. |
| `final_imputation_rules.csv`, `final_model_rules_internas.csv.gz` | Alternativas habilitadas por objetivo, perfil y entrenamiento; quedan también los candidatos descartados y sus motivos. |
| `final_imputations.csv`, `final_abstentions.csv`, `final_uncertainty.csv` | Las 648 decisiones individuales, las pendientes y sus motivos, y los intervalos donde fue posible estimar. |
| `matriz_observada_mM.csv`, `matriz_final_mM.csv`, `estadisticos_antes_despues.csv` | Observados originales, matriz de trabajo y efecto en los estadísticos; se distingue análisis con y sin sustitución general. |
| `configuracion_congelada.json`, `particiones/`, `aplicacion/` | Semillas, versiones, huellas, máscaras, dominio y predicciones por casilla. El orden de las columnas de cada NPZ figura en su vector `claves`; los códigos de motivo se definen en `fase3/modelos.py`. |

Los cuadernos 01–08 se abren desde `notebooks/`. Son instrumentos de lectura de los estudios, no ocho implementaciones del entrenamiento. El 07 explica la comparación científica y el 08 la decisión final. Los cuadernos 02–03 requieren las salidas de la fase I; 04–06 las de la II; 07–08 las de esta fase. Se pueden señalar resultados ya descomprimidos con `IPRE_RESULTADOS_F1`, `IPRE_RESULTADOS_F2` e `IPRE_RESULTADOS_F3`. Los gráficos de esta guía también se generan localmente.

Documentación de las bibliotecas: [KNNImputer](https://scikit-learn.org/stable/modules/generated/sklearn.impute.KNNImputer.html), [BayesianRidge](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.BayesianRidge.html), [IterativeImputer](https://scikit-learn.org/stable/modules/generated/sklearn.impute.IterativeImputer.html).
