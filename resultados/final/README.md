# Aplicación a ausencias reales · bloque 7

La matriz comparable final conserva 42 filas y 1.750 columnas con sus unidades de trabajo. Solo se completan metabolitos intracelulares en los 30 cultivos principales de Ishii. Nunca se introduce un valor imputado como predictor de otro. El conjunto experimental y las dos bases SQLite siguen intactos. El catálogo de los bloques 4–6 determina escenario, atributos, orden y radio de incertidumbre; no se seleccionaron modelos usando el aspecto de las distribuciones finales.

## Qué se pudo completar

Las 579 señales intracelulares de Ishii suman 17.370 posiciones en esos 30 cultivos. Había 4.206 valores medidos y 13.164 faltantes. De los 3.624 faltantes con no detección inespecífica y algún valor positivo de la misma señal en la fuente, 226 requieren revisión de identidad y 3.275 no tienen una regla validada y reajustable. Se completaron 123 (3,39 % de los candidatos; 0,93 % de todos los faltantes). Quedan 13.041 pendientes. Los otros 9.540 faltantes de la cohorte no cumplen el criterio inicial de candidatura. No se intentó completar los cuatro WT de otras diluciones ni las condiciones MMC2. En la máscara final, una celda fuera de diseño sigue marcada como tal.

| Resultado | Casillas |
|---|---:|
| Estimación específica por regresión OLS | 52 |
| Estimación específica por KNN | 25 |
| Estimación específica por iterativo | 15 |
| Sustitución general por mediana del entrenamiento en log | 31 |

Las 123 estimaciones cubren 25 señales. Solo una necesitó el escenario B (AMP cíclico); el cultivo que recibe esa estimación sigue siendo de Ishii. Los ceros observados nunca se reclasifican como huecos. Se permiten señales nominales de Ishii dentro de la fuente; los compuestos no resueltos, iones de identidad incierta y señales alternativas no curadas quedan fuera. No se interpreta una medición ausente en Gerosa como dato disponible del cultivo Ishii.

## Qué cambia estadísticamente

Las estadísticas pre y post usan los mismos 30 cultivos, por objetivo, con observaciones disponibles en cada etapa. Las diferencias reflejan la incorporación de estimaciones, no mediciones nuevas. La SD muestral disminuyó en 20 señales modificadas y aumentó en cinco. La mayor subida fue 0,1791 mM en CMP-N-acetylneuramate; su máximo observado era 0,262 mM y una estimación alcanzó 1,454 mM. En total hay cuatro estimaciones fuera del rango observado de Ishii: dos de citosina, una de ADP-ribosa y una de CMP-N-acetylneuramate. Se marcan sin recorte ni eliminación. En fumarato (23 mediciones y 7 estimaciones) la media pasó de 0,05927 a 0,05961 mM y la SD de 0,02175 a 0,01991 mM. Spearman fumarato–succinato pasó de 0,228 con 22 pares experimentales a 0,202 con 30 pares disponibles. Un coeficiente post puede reflejar relaciones introducidas por el modelo.

En la validación agrupada previa, A respondió a 2.665/4.206 consultas y B a 2.671/4.206; sus intervalos nominales del 90 % cubrieron respectivamente el 89,68 % y 89,52 % de las respuestas. Son resultados sobre valores positivos conocidos ocultados artificialmente, no una garantía sobre las no detecciones reales. Estas pueden depender de la concentración y no tienen un límite de detección cuantificado. La incertidumbre es el radio empírico de la regla en mM; no es la desviación de un posterior bayesiano. El análisis post no propaga esa incertidumbre a medias, SD o correlaciones. Las sustituciones generales deben distinguirse en cualquier análisis posterior.

## Reproducir y leer el detalle

Desde un checkout limpio, instalar requirements.txt y ejecutar en orden:

    python -m ipre
    python -m ipre.estudio
    python -m ipre.completar
    python -m unittest discover -s tests

Si ya están las matrices y el catálogo final de la misma ejecución, basta el tercer comando. Todos los detalles se escriben en resultados/final/. El resumen y la cobertura están publicados; las salidas individuales se regeneran localmente.

- **matriz_final.csv.gz** y **procedencia_final.csv.gz**: mismos ejes; observación, estimación específica, mediana general o código original de ausencia. Solo las columnas de concentración están en mM: las demás conservan sus propias unidades.
- **imputaciones.csv.gz**: cultivo, condición, serie, registro original, modelo, escenario, atributos del modelo y valores disponibles en el cultivo, z predicho, media y escala log del entrenamiento, mM y límites. En los imputadores multivariados el panel registrado no equivale a una contribución causal de cada atributo.
- **abstenciones.csv.gz**: una fila por ausencia intracelular registrada sin estimación, con causa y cohorte. Las combinaciones muestra–serie sin ensayo se identifican en la matriz de procedencia; no se cuentan como intentos fallidos.
- **cobertura.csv**: conteos y denominadores por objetivo en Ishii principal. **estadisticas.csv.gz**: media, mediana, varianza y SD muestrales, IQR, asimetría, mínimo, máximo y observaciones fuera de las cercas de Tukey por etapa. En ln solo se emplean valores positivos; los extremos son descriptivos, no se eliminan. No se interpreta la asimetría de series constantes.
- **correlaciones.npz**: filas = señales modificadas, columnas = todas las series comparables; rho de Spearman y número de pares pre/post en escala nativa y con log para concentraciones y abundancias. Las correlaciones entre dos series intactas no cambian. Se necesitan tres pares y variación; aumentar el número de pares mediante imputación no aumenta el número de observaciones experimentales independientes.
- **distribuciones_cobertura.png**: cajas, mediciones e imputaciones, cambio de SD, cobertura y radios. **disponibilidad_correlacion.png**: máscaras y correlaciones antes/después. **validacion_residuos.png**: valores externos conocidos frente a predichos y distribución del error por escenario. **insumos.json**: huellas de entradas de esta ejecución.

El análisis de sensibilidad (sensibilidad.csv, generado localmente) compara las señales afectadas en tres estados: mediciones originales, matriz con todas las estimaciones y copia sin las cuatro estimaciones fuera del rango experimental. La matriz final conserva las cuatro con su marca. El notebook principal presenta el contraste y distingue las sustituciones generales.

![Comparación descriptiva en mM](sensibilidad.png)
