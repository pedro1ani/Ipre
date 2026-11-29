# Cuándo aporta información una proteína de Ishii

Esta fase estudia si una proteína medida en un cultivo ayuda a reconstruir la concentración de un metabolito en ese mismo cultivo. Se evalúan concentraciones **conocidas que se ocultan**. Los 648 huecos reales reciben un diagnóstico de factibilidad; sus concentraciones quedan vacías.

**Resultado.** En 30 cultivos hay 135 señales de metabolitos y 67 proteínas catalogadas. Hay alguna proteína medida en 26 cultivos. De las 67, 61 tienen alguna medición y 57 permiten estudiar al menos una recta. De las 9.045 parejas posibles, 7.499 (132 metabolitos) alcanzan el mínimo para ajustar una recta en la cohorte completa. Ese mínimo se comprueba otra vez en cada entrenamiento. Un ajuste posible no garantiza una predicción útil.

**¿Mejora al añadir una proteína?** Se comparan una regresión con tres metabolitos y la misma regresión con una proteína adicional, en los mismos cultivos de entrenamiento y prueba. El MAE micro cambia **+0,0021 mM** al apartar perturbaciones (2.569 mediciones comunes) y **−0,0030 mM** al apartar series (2.342). Los intervalos de ambas diferencias incluyen cero. De 109 objetivos con diez o más predicciones comunes en cada prueba, el MAE baja en ambas para 23; es una señal exploratoria. No hay respaldo para añadir una proteína de forma automática.

![Cambio de error en mediciones comunes al comparar los modelos](efecto_global.png)

En los faltantes reales hay **0 favorables, 373 condicionados, 103 riesgosos y 172 no evaluables** con los criterios de esta fase. De estos últimos, 121 están en cultivos sin ninguna proteína medida. La categoría de una casilla resume la mejor alternativa que tiene; en la tabla por pareja figuran también las que quedan fuera de rango o carecen de medición.

## Cómo se usa

Con el entorno de la raíz del repositorio y su archivo `requirements.txt`:

```bash
python -m fase2
python -m unittest discover -s tests -p test_fase2.py
```

El primer comando verifica las fuentes, calcula las tablas y guarda `salida_protocolo/IPre_Fase_II_resultados.zip`. Descarga una copia fijada de [iML1515](https://bigg.ucsd.edu/models/iML1515) y comprueba su SHA-256. Para trabajar sin internet, use `python -m fase2 --modelo /ruta/iML1515.json` con [el JSON de la revisión utilizada](https://raw.githubusercontent.com/SysBioChalmers/Ecoli-GEM/fea539283a3d4bfac5c115f7de93261ae614ef8b/model/iML1515.json). La variable `IPRE_DETALLE` permite elegir otra carpeta para los resultados. No se requieren resultados precalculados.

| Pregunta | Archivo que conviene abrir |
| --- | --- |
| ¿Qué se midió, en qué unidades y en qué cultivos? | `protein_inventory.csv`, `protein_gene_mapping.csv`, `multiomics_sample_mapping.csv` |
| ¿Cuáles son las concentraciones originales y cuántas coinciden? | `multiomics_matrix.csv`, `multiomics_missingness.csv`, `disponibilidad.png` |
| ¿Cómo llego a la hoja y a la celda originales? | `protein_run_trace.csv.gz`, `metabolite_trace.csv.gz` |
| ¿Existe una reacción documentada? | `biological_protein_metabolite_mapping.csv`, `identidad_metabolitos_red.csv` |
| ¿Qué muestra el ajuste y qué tan estable es? | `protein_metabolite_regressions.csv`, `protein_metabolite_spearman.csv`, `relaciones_y_dominio.png` |
| ¿Funciona en otros cultivos y aporta algo frente a otros predictores? | `regression_validation.csv`, `protein_predictor_ranking.csv`, `paneles_validacion.csv`, `paneles_comparacion_global.csv` |
| ¿En qué tratamientos se selecciona cada proteína? | `seleccion_anidada.csv`, `atributos_por_particion.csv.gz` |
| ¿Qué sucede donde el metabolito falta de verdad? | `mann_whitney_results.csv`, `distribution_effect_sizes.csv`, `extrapolation_analysis.csv`, `imputation_feasibility.csv` |

## Bloque 4 · Unión por cultivo

`datos.py` usa las dos bases SQLite en modo lectura y coteja los resultados con las fuentes analíticas. Una fila representa un cultivo biológico, no una corrida. Los cinco análisis técnicos de RF03 se resumen por la mediana de las abundancias observadas de cada proteína. La fecha o el gen mutado no sustituyen al identificador de cultivo. Compartir cultivo tampoco acredita que se analizara la misma alícuota en ambas técnicas.

Las columnas `met:` están en **mM**; las columnas `prot:`, en **mg de proteína/g de peso celular seco** (Ishii, hoja *generals*). En la fuente proteómica completa se conservan 5 ceros numéricos y 361 blancos de ensayo. El protocolo no separa no detección de señal por debajo del límite; no se imputan ceros ni se estima ese límite. La tabla de muestras distingue también la ausencia de columna física y la cabecera sin datos. Las cuatro condiciones WT a otras diluciones quedan como inventario. Gerosa MMC2 contiene **cambios estimados de abundancia a partir de transcritos** y MMC3, reporteros GFP/OD; no se añaden como concentraciones proteicas de Ishii. Las concentraciones metabólicas originales de Gerosa permanecen en mM.

## Bloque 5 · Bioquímica y predicción

- **Mapa:** `red.py` une símbolo o sinónimo de gen documentado, regla génica, reacción y metabolito citosólico en iML1515 (K-12 MG1655). El respaldo de MMC4 queda distinguido de la equivalencia genética. No se ha verificado la secuencia de BW25113 ni la actividad individual de una subunidad. Una relación directa comparte reacción; una cercana tiene una reacción intermedia conectada por un compuesto citosólico no ubicuo (hasta 20 reacciones, excluidos cofactores moneda). Para una relación cercana solo se admiten reacciones citosólicas con respaldo génico. Se conservan el intermediario y ambas reacciones. Una coincidencia estadística no resuelve una identidad química dudosa.
- **Rectas:** `regresion.py` ajusta metabolito en mM en función de proteína en mg/g, con al menos 10 pares originales, 5 perturbaciones y variación en ambas medidas. Registra pendiente, intercepto, Pearson, Spearman y R². El IC del 95 % y la prueba de la pendiente usan un error estándar por grupo (aproximado con pocos grupos); la prueba bilateral de Spearman permuta perturbaciones completas con el mismo perfil de series. Cada familia recibe correcciones BH y BY. Hay 412 pendientes con BH < 0,05 y ninguna correlación de Spearman supera esa corrección en la prueba restringida. Son hipótesis y supuestos diferentes.
- **Diagnóstico:** se compara la recta con un término cuadrático, se localiza la máxima distancia de Cook, se omiten grupos y series completos y se contrasta la pendiente con otra ajustada por serie y captación de carbono (`q_C`, mmol C/g de peso seco/h; 27 cultivos con dato). Se usa la recta sin ajustar en esas mismas filas para distinguir el cambio de muestra. La dilución es 0,2 h⁻¹ en los 30 cultivos; no permite separar un efecto propio del crecimiento. Ninguna asociación se interpreta como causal.
- **Prueba externa:** `validacion.py` utiliza las cinco particiones por perturbación y las cinco por serie de la fase I. Las 3.402 mediciones originales son las mismas en ambas pruebas. La verdad se mantiene fuera del ajuste; en KNN3 se oculta el propio objetivo. Se publican MAE, RMSE y sesgo en mM, número de grupos, cobertura, MAE de la mediana de los mismos donantes y MAE del KNN metabólico en casillas comunes. Los valores negativos y las proteínas ausentes dan lugar a abstención. La sensibilidad log–log solo admite parejas estrictamente positivas en entrenamiento y consultas positivas; la exponencial devuelve una estimación de centro geométrico en mM, sin sumar constantes. Se comparan escalas sobre la intersección de predicciones. Los modelos que solo ven proteínas son invariantes a ocultar otros metabolitos; la comparación incremental se limita a máscaras individuales.
- **Paneles:** `paneles.py` evalúa una proteína, tres proteínas con regresión ordinaria y tres con Ridge (`alpha=1` o `10`). Se requieren casos completos. Ridge estandariza con las medias y desviaciones del ajuste. El orden de candidatos se decide en cada entrenamiento: **puntaje = |Spearman| × pares medidos / cultivos con objetivo medido**. Si el objetivo se midió 20 veces, una proteína con |ρ| = 0,90 y 10 pares recibe 0,45; otra con |ρ| = 0,60 y 18 pares recibe 0,54 y queda primera. Es un criterio para elegir columnas. El modelo estima la concentración después.
- **Elección interna:** se excluyen candidatos con menos de 10 predicciones internas o con menos del 80 % de la cobertura del mejor candidato proteico. Se comparan los restantes con la mediana en la intersección común, con al menos 10 mediciones, cinco grupos y dos de los tres bloques internos. Gana el menor MAE promediado por grupo; sin soporte queda la mediana. Los atributos se vuelven a elegir en el entrenamiento externo. Además, la comparación incremental usa tres metabolitos ponderados, con y sin la primera proteína, manteniendo Ridge, escala y cultivos fijos. En `paneles_comparacion_global.csv`, *micro* da un voto a cada medición, *macro* a cada objetivo. Los intervalos remuestrean 5.000 veces los grupos con sus predicciones externas ya calculadas; no incorporan la incertidumbre de volver a entrenar con otros experimentos.

## Bloque 6 · Dominio de aplicación

`factibilidad.py` compara la proteína en cultivos donde el metabolito se midió (A) o falta de verdad (B). Para Mann–Whitney usa una mediana por perturbación y excluye grupos con cultivos de ambos tipos. La orientación de la biserial es positiva cuando A tiende a ser mayor. El p bilateral automático de SciPy es descriptivo sin estratificar. La prueba principal reasigna A/B entre perturbaciones con el mismo perfil de series; exige al menos tres grupos de cada lado y veinte asignaciones admisibles. Se corrigen las comparaciones probadas. Solo 1.785 de las 9.045 parejas permiten esa prueba; ninguna supera BH al 5 %. Esto no demuestra equivalencia. Los cuantiles y el solapamiento de rangos se describen aparte por cultivo.

Para cada hueco, se excluye **su grupo** al calcular el rango de entrenamiento. Sin proteína o entrenamiento suficiente se devuelve *no evaluable*. Estar fuera del mínimo–máximo o presentar un desplazamiento grande (|biserial| ≥ 0,50, tres grupos por lado) indica *riesgosa*. Sin predicciones externas comparables tampoco se puede evaluar el caso. Una cola entre el límite y el percentil 10 o 90, o una ventaja incierta, dan *condicionada*.

*Favorable* exige simultáneamente: estar entre los percentiles 10 y 90; ventaja frente a mediana y KNN en ambas pruebas (al menos 10 comparaciones con cada control, cinco grupos, tres bloques y mejor que la mediana en la mayoría de grupos y bloques); relación directa documentada **o** proteína seleccionada por el panel en al menos tres de cinco entrenamientos externos por perturbación; y comparación distribucional evaluable con |biserial| < 0,30. Es un filtro de revisión, no una probabilidad de acierto. La falta de anotación biológica no descarta un candidato estadístico. El ranking examina miles de parejas; escoger el mejor resultado externo no equivale a una validación independiente de esa elección.

Las predicciones externas sin redondear están en `predicciones_externas.npz`; sus ejes son diseño de validación (perturbación, serie), cultivo, proteína, objetivo. Las matrices de verdad, KNN y bloque tienen solo los ejes que les corresponden. Los faltantes reales llevan NaN. `mascaras_individuales.csv.gz`, `configuracion.json` y `SHA256SUMS.txt` permiten comprobar el orden, las fuentes, las particiones, las versiones y los archivos entregados.
