# Evaluación global de Ishii

El análisis aplica la política `tolerancia_5` a las series intracelulares de los 30 cultivos principales de Ishii. Las unidades de recuento son la serie analítica y la celda serie–cultivo. Un mismo compuesto puede estar representado por más de una serie.

## 1. Qué falta y dónde

El inventario cruza 579 series con 30 cultivos. De las 17.370 celdas, 4.206 registran una concentración positiva y 13.164 tienen el código de no detección inespecífica. En este cruce hay cero registros de cero medido y cero ausencias por diseño. El programa conserva el código experimental y cuenta por separado cualquier otro valor o motivo de ausencia.

| Situación en los 30 cultivos | Series | No detecciones | Faltantes elegibles |
| --- | ---: | ---: | ---: |
| Ninguna medición positiva | 327 | 9.810 | 0 |
| Serie con todos sus valores medidos | 48 | 0 | 0 |
| Identidad analítica pendiente de revisión, con positivos y no detecciones | 20 | 226 | 0 |
| Serie con al menos un positivo, una no detección e identidad admitida | 184 | 3.128 | 3.128 |
| **Total** | **579** | **13.164** | **3.128** |

El mapa superior identifica las mediciones positivas y distingue las no detecciones elegibles de las excluidas. Las barras inferiores cuentan los faltantes elegibles en cada cultivo. Las tablas por perturbación y cultivo permiten distinguir un grupo con varias muestras de un cultivo individual con muchas ausencias. El código de no detección de Ishii deja indeterminada la causa de cada ausencia.

## 2. Cuánto se recupera

Cada celda elegible tiene un desenlace. Una estimación específica utiliza predictores medidos en el cultivo. Una sustitución por mediana utiliza el valor central aprendido con los donantes. Una abstención deja la concentración sin estimar. El denominador de la cobertura incluye los tres desenlaces. Los tramos describen el número de cultivos con un valor positivo de la serie.

| Cultivos con medición positiva | Series | Faltantes | Con predictores | Con mediana | Sin estimación | Cobertura total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1–5 | 63 | 1.714 | 0 | 645 | 1.069 | 37,6 % |
| 6–14 | 46 | 997 | 592 | 378 | 27 | 97,3 % |
| 15–29 | 75 | 417 | 391 | 18 | 8 | 98,1 % |
| **Total** | **184** | **3.128** | **983** | **1.041** | **1.104** | **64,7 %** |

Se completaron 2.024 celdas. De las 184 series, 126 quedaron completas, 20 recibieron algunas estimaciones y 38 conservaron todos sus faltantes. Las 983 estimaciones específicas representan el 31,4 % de los faltantes elegibles y se distribuyen entre KNN (683), BayesianRidge en el imputador iterativo (188) y regresión lineal por mínimos cuadrados (112). En el tramo con uno a cinco positivos, todas las imputaciones provienen de la mediana. La proporción de faltantes con predictores propios del cultivo llega al 59,4 % en el tramo de 6–14 positivos y al 93,8 % en el de 15–29. Los tramos describen el resultado observado y se calculan después de aplicar el selector.

## 3. Qué calidad tienen las estimaciones

Se ocultan concentraciones positivas en cinco bloques externos que reservan perturbaciones completas. Dentro de cada entrenamiento se comparan las opciones en tres bloques internos. La referencia fija es la mediana de Ishii (`A/C0/mediana/0`), estimada en la escala logarítmica del protocolo y devuelta a mM. La regla y la referencia se emparejan por bloque, cultivo, perturbación y concentración experimental. Cada MAE comparativo emplea únicamente las celdas con respuesta de ambos métodos.

De 2.392 positivos ocultos, 2.159 admitieron comparación pareada. En las 184 series elegibles, la regla obtuvo un MAE menor en 52, equivalente dentro de tolerancia numérica en 44 y mayor en 39. En las otras 49 series faltaron pares. Al restringir el análisis a las 146 series que recibieron una imputación real, los recuentos son 52, 42, 39 y 13. La validación y la aplicación real responden preguntas distintas.

El MAE micro da el mismo peso a cada celda comparable. El MAE macro da el mismo peso a cada serie comparable. La diferencia por serie es MAE de la regla menos MAE de la mediana. Un valor negativo indica una mejora. La mejora porcentual divide la reducción por el MAE de la mediana y queda vacía si ese denominador es cero.

| Sensibilidad del MAE micro | Pares | Regla (mM) | Mediana (mM) |
| --- | ---: | ---: | ---: |
| Todas las predicciones comunes | 2.159 | 1,3981 | 0,2240 |
| Se omite solo la predicción de mayor error de la trietanolamina | 2.158 | 0,1763 | 0,2241 |
| Se omite la serie completa de trietanolamina | 2.132 | 0,1780 | 0,2265 |

La evaluación principal conserva la predicción extrema. Procede de una regresión lineal que recibió un valor de la tasa de producción de etanol fuera del rango de sus donantes. La transformación inversa de la predicción a mM amplificó esa extrapolación. Las otras dos filas miden su influencia sobre el promedio con los modelos ya ajustados. El error se pudo medir en positivos ocultos. La concentración real de las no detecciones sigue siendo desconocida.

## Figuras y tablas del informe

Abra el [notebook global](notebooks/analisis_global.ipynb) para reproducir desde los CSV los mapas del inventario completo y de las series elegibles, el desglose por cultivo y perturbación, la cobertura por tramo y por número de positivos, los métodos, las abstenciones, las comparaciones de MAE y la sensibilidad. El [notebook individual](notebooks/analisis.ipynb) reconstruye la decisión para una serie. Ambas vistas explican los denominadores y exportan cada figura a 320 dpi. La exportación SVG se activa en la celda de parámetros.

La evaluación completa conserva la trietanolamina. El cuaderno calcula además el efecto de retirar la serie con mayor reducción absoluta del MAE y el efecto conjunto de retirarla junto a la trietanolamina. La elección de estos extremos es retrospectiva. Para las diferencias relativas se requiere un MAE de referencia positivo.

El lector verifica las claves de las celdas y contrasta los recuentos, errores y denominadores de los CSV detallados. En una carpeta sin resultados indica cómo generarlos. Una exportación de solo caracterización permite consultar el inventario. Si no existe el nombre canónico de un CSV, se admite una copia con sufijo numérico de descarga. Si existen varias, se debe identificar la ejecución deseada mediante el nombre canónico.

| Campo de trazabilidad | Interpretación y compatibilidad |
|---|---|
| `prioridad` en `aplicaciones.csv` | Primera opción o respaldo efectivamente aplicado. Con exportaciones antiguas, el papel en la jerarquía se declara indeterminado. |
| `soporte_predictores` en las predicciones externas de trietanolamina | Valor del predictor y rango de sus donantes en el bloque externo. Una exportación que carece de este campo todavía permite localizar el error y medir su influencia. |

## Reproducción y archivos

Ejecutar desde la raíz del repositorio con las dependencias de `requirements.txt`. La primera orden genera el inventario y el mapa. La segunda ejecuta los tres bloques. El parámetro opcional `--procesos N` distribuye series independientes entre N procesos. El valor predeterminado es uno.

```bash
python -m ipre.analisis_global --solo-caracterizar
python -m ipre.analisis_global
python tests/verificar_notebooks.py
python -m unittest discover -s tests -v
```

Los resultados se generan en `resultados/global_ishii/` o en la carpeta indicada con `--salida`. Los archivos con filas por cultivo se generan localmente. Los identificadores de bloque de los CSV originales van de 0 a 4.

| Qué consultar | Archivos |
| --- | --- |
| Decisión y motivo para cada serie | `reconciliacion.csv`, `caracterizacion_series.csv`, `control_recuentos.csv` |
| Ubicación y motivo de los faltantes | `mapa_faltantes.png`, `mapa_faltantes.csv`, `faltantes_por_cultivo.csv`, `faltantes_por_perturbacion.csv` |
| Cobertura, métodos y abstenciones | `cobertura_tramos.csv`, `cobertura_tramos.png`, `cobertura_series.csv`, `metodos_por_serie.csv`, `aplicaciones.csv` |
| Error pareado y resultados por serie | `calidad_series.csv`, `predicciones_pareadas.csv`, `delta_MAE_series.png` |
| Predicciones de trietanolamina y sensibilidad | `trietanolamina_bloques.csv`, `trietanolamina_predicciones.csv`, `sensibilidad_global.csv` |
