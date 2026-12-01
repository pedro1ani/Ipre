# Resultados de validación

Se ocultaron 4.206 mediciones intracelulares positivas de 252 series en los 30 cultivos principales de Ishii. Cada grupo de perturbación se apartó por completo. La matriz descriptiva contiene también series sin cobertura o sin variación. De las 579 series intracelulares Ishii, 327 no tuvieron una medición positiva evaluable en estos cultivos.

| Escenario de la regla | Respuestas / intentos | MAE entre respuestas (mM) | Sesgo (mM) | Cobertura del intervalo entre respuestas |
|---|---:|---:|---:|---:|
| A: Ishii | 2.665 / 4.206 | 0,204 | −0,019 | 89,68 % |
| B: Ishii + MMC2 | 2.671 / 4.206 | 0,200 | −0,027 | 89,52 % |

En las 2.655 **mismas celdas** donde ambas reglas respondieron, el MAE pasó de 0,20454 a 0,20120 mM. B mejoró en dos de cinco bloques; no hay base para añadir Gerosa en todos los casos. Al exigir evidencia por objetivo, 64 pasan el filtro externo de A y dos el de B (ADP y AMP cíclico). Al reajustar el catálogo, una señal de A queda sin opción admisible. La decisión final es **63 para A, dos para B y 514 abstenciones** (327 sin verdad evaluable). Estos recuentos son **series**, no huecos rellenados. La recomendación por objetivo se construyó tras la evaluación externa y no es una prueba independiente de la propia recomendación.

## Proteínas y disponibilidad

155 series objetivo tienen al menos una proteína con cuatro observaciones emparejadas en Ishii principal. Para 91 hay además al menos un hueco con una proteína de ese conjunto medida. Ese es el techo por disponibilidad bajo el filtro, no la cantidad de metabolitos para los que se validó el aporte proteico.

La regresión simple solo proteica exploratoria respondió en 837 celdas de 128 objetivos. La combinación de un metabolito y una proteína respondió en 561 celdas; en esas mismas celdas su MAE fue 0,2441 mM, frente a 0,2062 con un metabolito. Frente a dos metabolitos, en 555 celdas comunes, el resultado fue 0,2465 frente a 0,2071. Ninguna alternativa proteica llegó a ser elegida por la regla en consultas externas. El panel ampliado de tres bloques no produjo predicciones externas. Con estos tamaños no es posible concluir que las proteínas carezcan de relación biológica.

Las perturbaciones zwf, gapC y gpmB presentaron los mayores MAE globales entre las respuestas de A (0,522; 0,398; 0,391 mM). El conjunto de objetivos respondidos varía entre condiciones; ese orden no identifica una causa fisiológica.

## Cómo leer los archivos

- global.csv: error y cobertura de cada método, macro y micro; decision_por_objetivo.csv: recomendación y disponibilidad de verdad por señal.
- disponibilidad_objetivos.csv: soporte y coincidencia con huecos; inversion.csv: sesgo de la predicción central frente a la media con corrección por residuos.
- Localmente: spearman.npz, atributos.csv.gz, coeficientes.csv.gz, estabilidad.csv.gz, predicciones.csv.gz, reglas_internas.csv.gz, metricas.csv.gz, comparaciones.csv.gz, residuos_externos.csv.gz, condiciones.csv y figuras. Identificadores de demostración y valores ocultados no se publican individualmente en GitHub.
