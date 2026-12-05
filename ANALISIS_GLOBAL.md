# Evaluación global de Ishii

Esta etapa complementa el notebook individual sin alterar las reglas de selección, las fuentes, ni los modelos. La política evaluada es `tolerancia_5`.

## Ejecución local

```bash
python -m ipre.analisis_global --solo-caracterizar
python -m ipre.analisis_global
python -m unittest discover -s tests -p test_analisis_global.py -v
```

La segunda ejecución reajusta y valida cada serie elegible; puede ser considerablemente más costosa que el ejemplo individual. Los resultados se guardan localmente en `resultados/global_ishii/` (no versionados). No es necesario crear notebooks adicionales.

## Bloque 1. Caracterización

Inventario de las series intracelulares originadas en Ishii, incluidas las homologadas. Una fila por serie y cultivo principal. Positivos, ceros, no detecciones, fuera de diseño, otros códigos de ausencia y otros valores se contabilizan separadamente. El código original se conserva; un código desconocido no se interpreta automáticamente como ausencia por diseño. Se informa si no hay positivos, no hay no detecciones candidatas, hay identidad pendiente o la serie es elegible. Los conteos 579, 184 y 3128 son referencias a verificar, no constantes usadas para decidir o modificar los datos.

Salidas: caracterizacion_series.csv, reconciliacion.csv, control_recuentos.csv, mapa_faltantes.csv, faltantes_por_perturbacion.csv, faltantes_por_cultivo.csv y mapa_faltantes.png (ejecución completa).

## Bloque 2. Cobertura

Cada faltante autorizado se contabiliza una sola vez: estimación específica, sustitución por mediana o abstención. La identidad se comprueba aparte de la condición candidata. Los tres tramos (1–5, 6–14 y 15–29 positivos) son descriptivos; no intervienen en el selector. Se calculan tasas con denominador de faltantes elegibles, no de predicciones emitidas. Se exportan cobertura_series.csv, cobertura_tramos.csv, metodos_por_serie.csv y cobertura_tramos.png; aplicaciones.csv contiene trazabilidad local.

## Bloque 3. Calidad

La jerarquía y la configuración fija A/C0/mediana/0 se comparan sobre idénticas celdas positivas ocultas en los cinco bloques externos; los ajustes se realizan únicamente en el entrenamiento de cada bloque. La mediana de referencia es la implementación existente en escala logarítmica, invertida a mM; cuando no se ajusta o no responde, esa celda no forma parte del contraste. Se conserva la cantidad de respuestas de cada método, las comunes y las series sin comparación. Delta MAE = MAE regla − MAE mediana; mejora porcentual = 100 × (MAE mediana − MAE regla)/MAE mediana, indefinida con referencia cero. Empates numéricos se distinguen de mejoras.

Se exportan calidad_series.csv, predicciones_pareadas.csv, delta_MAE_series.png y trietanolamina_bloques.csv junto con sus predicciones locales. Se identifica la trietanolamina por nombre o ID (trietanolamina/triethanolamine); si no hay coincidencia, comprobar la etiqueta del catálogo. sensibilidad_global.csv compara MAE micro (ponderado por celdas comunes) y macro (promedio de MAE por serie) con y sin dicho caso, sin cambiar la selección ni borrar mediciones. No se interpreta la exclusión como una mejora real del protocolo.

La cobertura no implica exactitud, y una mediana no recupera información específica del cultivo. Los MAE en mM de series de escalas distintas no son directamente comparables biológicamente. Los análisis son descriptivos y no prueban superioridad estadística.
