# IPre · Imputación de metabolitos intracelulares de *E. coli*

Para una serie de Ishii, el estudio pregunta qué mediciones del cultivo permiten estimar el metabolito, cuánto error tuvo esa decisión en perturbaciones independientes y qué respaldo tiene cada hueco completado. El ejemplo del notebook es **succinato**. En él se pueden seguir tres imputaciones, desde sus dos predictores medidos hasta su intervalo bayesiano en mM. [Notebook](notebooks/analisis.ipynb) · [Método y verificación por bloque](METODO.md)

## Ejecutar el estudio

Desde la raíz del repositorio, con Python 3.12 y un entorno virtual activado, ejecuta lo siguiente.

```bash
python -m pip install -r requirements.txt
python -m ipre --buscar fumarato
python -m ipre "comun:succ"
jupyter execute notebooks/analisis.ipynb --timeout=600
python -m unittest discover -s tests -v
```

En Jupyter basta cambiar `objetivo` y ejecutar todas las celdas. En terminal se acepta el nombre o identificador de la serie. Si aparecen varias series con el mismo nombre, usa el ID del ensayo. `python -m ipre preparar` exporta opcionalmente la matriz, la máscara y la trazabilidad. Cada ejecución lee las mediciones originales y escribe en su carpeta bajo `resultados/objetivos/`.

## Datos y flujo

Las 42 filas representan 30 cultivos principales de Ishii, cuatro WT a otras diluciones para descripción y ocho condiciones estacionarias de Gerosa MMC2. Las 1.750 series y dos covariables distinguen ensayo, compartimento y corrida. El catálogo contiene 602 series intracelulares distintas. Hay 579 en Ishii, 43 en MMC2 y 20 homologadas. La conversión de Gerosa usa 2,3 mL/g de peso seco. MMC3 y MMC4 se conservan como material de referencia. [Inventario](auditoria/README.md)

1. Se identifica la serie, las mediciones positivas y las no detecciones elegibles. Se aplica ln a las concentraciones y abundancias positivas. Flujos y tasas conservan su signo.
2. Cada entrenamiento ajusta su propio `StandardScaler` y recalcula Spearman para ordenar predictores medidos. La mediana, KNN, OLS y el iterativo con BayesianRidge compiten en cobertura y error. La opción A usa Ishii. La B añade MMC2 al entrenamiento cuando su aporte se puede comprobar con el mismo panel.
3. Tres particiones internas eligen la jerarquía por metabolito. Cinco externas, agrupadas por perturbación, comprueban cómo responde al ocultar positivos. Las tres políticas adaptadas son original, menor MAE y margen del 5 %. El margen exige `MAE_alternativa <= 1.05 * MAE_referencia` sobre mediciones comunes.
4. El reajuste definitivo aplica la primera opción disponible a cada hueco. Cuando responde BayesianRidge, su estimador ajustado entrega la predicción y la desviación con `predict(return_std=True)`. Cada límite se invierte a mM. Mediana, KNN y OLS conservan su predicción puntual y dejan vacíos los campos de incertidumbre.
5. Mann–Whitney compara los predictores experimentales de donantes y candidatos por perturbación. El soporte describe la posición de cada cultivo respecto de sus donantes. Ambos diagnósticos se reportan junto con el análisis pre y post. Las estimaciones nunca entran como mediciones de otro ajuste.

## Qué ocurrió en los seis metabolitos

La política del 5 % completó **62 de 62 huecos reales**. Hubo **36 estimaciones específicas y 26 sustituciones por mediana**. En la versión de referencia se completaban 11, todas específicas. Los resultados siguientes corresponden al reajuste en los 30 cultivos y a la evaluación externa de la jerarquía. La jerarquía se vuelve a elegir dentro de cada bloque. [Comparación de las tres políticas](resultados/comparacion_seis.csv) · [Versión de referencia](https://github.com/pedro1ani/Ipre/tree/fbd134e57fa292eb827dd73f489bf4d1de3d96ec)

| Serie | Método aplicado a los huecos y mediciones usadas | Específicas / medianas | Ocultas respondidas, antes → ahora | MAE externo (mM) | RMSE (mM) | R² | Sesgo (mM) |
|---|---|---:|---:|---:|---:|---:|---:|
| Fumarato | KNN, k=3, CDP | 7 / 0 | 23 → 23 de 23 | 0,02056 | 0,02516 | −0,399 | −0,00367 |
| PEP | KNN, k=3, tasa de consumo de oxígeno. Mediana de respaldo | 6 / 2 | 9 → 22 de 22 | 0,07265 | 0,08874 | −1,163 | +0,00938 |
| Succinato | BayesianRidge iterativo, TDP y TMP | 3 / 0 | 21 → 27 de 27 | 0,02252 | 0,03075 | −0,054 | −0,00179 |
| AMP cíclico | OLS, NADP y señal de ion divalente de malonil-CoA | 1 / 0 | 29 → 29 de 29 | 0,00217 | 0,00278 | −0,045 | −0,00011 |
| 2-oxoglutarato | KNN, k=3, asparagina y glucosa-6-fosfato | 19 / 0 | 0 → 11 de 11 | 0,01515 | 0,02223 | −0,147 | −0,00727 |
| NADH | Mediana de seis positivos Ishii | 0 / 24 | 0 → 6 de 6 | 0,06432 | 0,06966 | −0,293 | +0,00329 |

Los seis grupos de imputaciones reales se apoyaron en Ishii. Para AMP cíclico se eligió también un respaldo KNN con MMC2 que no intervino en el único hueco real. En NADH, repetir una mediana en 24 filas redujo la SD de 0,0671 a 0,0279 mM. En 2-oxoglutarato, 15 de 19 estimaciones usaron al menos un predictor fuera del rango de los donantes compatibles. En succinato, los tres cultivos estaban dentro de los rangos individuales y dos quedaban fuera del 80 % central de algún predictor.

**Efecto de retirar las restricciones anteriores.** Las configuraciones que hoy completan los ocho PEP y los 19 2-oxoglutaratos habían quedado descartadas por la amplitud del intervalo. La regla de nueve perturbaciones impedía los 24 reemplazos por mediana en NADH. En las 82 mediciones con predicción en ambas versiones el MAE conjunto, ponderado por celda, pasó de 0,01626 a 0,02079 mM. En las nueve mediciones comunes de PEP pasó de 0,03583 a 0,07498 mM. Los seis R² externos actuales son negativos. Completar más celdas tiene un coste y el error real de las no detecciones sigue sin observarse.

**Efecto propio del 5 %.** Con los nuevos criterios, el margen añade dos medianas de PEP frente a la política del 0 %. Ambas contestan las mismas 118 mediciones externas. El MAE pareado del 5 % cambia −2,05 % en fumarato, −6,48 % en AMP cíclico y +10,95 % en 2-oxoglutarato, con igual resultado en los otros tres. El umbral se comprueba en los datos internos de cada entrenamiento.

### Incertidumbre, comparabilidad y aporte de información

- **Incertidumbre individual.** Las tres imputaciones reales con desviación nativa son de succinato. El ajuste utilizó TDP y TMP medidos en 26 donantes. El notebook calcula y muestra la estimación y los límites para cada uno de los tres cultivos. El ancho depende del cultivo. La desviación estima la dispersión de una nueva respuesta bajo el modelo.
- **Comprobación externa.** La jerarquía del 5 % emitió 18 intervalos en las 118 mediciones ocultas. Contuvieron la verdad 3/4 en fumarato, 6/8 en PEP y 4/6 en AMP cíclico, en total 13/18 (72,2 %). Para succinato se eligieron otros métodos en los cinco bloques externos. Así, la jerarquía externa no ofrece una tasa de acierto de intervalos para sus tres huecos reales. Cada configuración bayesiana evaluada tiene su diagnóstico independiente en `comparacion_modelos.csv`.
- **Desviación frente a error.** En las tres series con intervalos externos de la jerarquía, Spearman entre σ en ln y el error absoluto en ln fue +0,60, −0,79 y +0,26 para fumarato, PEP y AMP cíclico, respectivamente. El signo cambió y apenas hay entre cuatro y ocho puntos por serie. Estos datos no sustentan una relación consistente.
- **Mann–Whitney.** Dentro de Ishii hubo seis predictores con q < 0,05 en NADH, cuya jerarquía final solo usó mediana. Ningún predictor aplicado con un contraste evaluable alcanzó ese umbral en los seis objetivos. Para TDP y TMP de succinato y para los predictores aplicados de AMP cíclico solo quedó una perturbación candidata independiente. Para CDP y fumarato se compararon 19 frente a cuatro perturbaciones, con dos mixtas excluidas, U=32, q=0,899 y biserial −0,158. La falta de significación admite diferencias que el estudio tiene poca potencia para detectar. Estos datos tampoco establecen una relación entre el valor p y el MAE. En 2-oxoglutarato ambos predictores aplicados tuvieron q=1 y aun así 15 cultivos quedaron fuera de algún rango.
- **Fuentes y familias.** En los contrastes externos con soporte hubo una configuración favorable de dos al añadir proteínas para succinato y tres de cuatro al añadir flujos para 2-oxoglutarato. Ninguno desplazó al panel de metabolitos en esos reajustes finales. Para las adiciones de ARNm no se encontró una ventaja estable en los casos evaluables. MMC2 tuvo contrastes desfavorables para algunas configuraciones y ninguno favorable con los criterios descriptivos en los seis objetivos. Las tablas por objetivo identifican los paneles y las mediciones que sostienen cada comparación.

## Dónde leer cada resultado

| Pregunta | Archivos en la carpeta del objetivo |
|---|---|
| ¿Qué se midió? ¿Qué se puede completar? | `caracterizacion.csv`, `disponibilidad.csv`, `disponibilidad_atributos.csv` |
| ¿Qué series varían juntas? ¿Se parecen los cultivos? | `spearman.csv`, `mannwhitney.csv`, `ajustes_y_predictores.csv.gz` |
| ¿Qué error tuvo cada método? | `validacion.csv` (política del 5 %), `validacion_protocolos.csv`, `predicciones_configuraciones.csv.gz`, `comparacion_modelos.csv` |
| ¿Por qué se eligió una jerarquía? | `seleccion_interna_final.csv`, `seleccion_por_bloque.csv`, `restricciones.csv`, `efecto_tolerancia.csv`, `metodologia_seleccionada.json` |
| ¿Aporta información una fuente o una familia? | `comparacion_fuentes.csv`, `comparacion_atributos.csv`, `evidencia_incremental.csv` |
| ¿Qué pasó en cada hueco y con qué respaldo? | `imputaciones.csv`, `abstenciones.csv`, `serie_final.csv`, `aplicacion_protocolos.csv` |
| ¿Cómo cambiaron concentración, dispersión y relaciones? | `estadisticas_pre_post.csv`, `cambios_pre_post.csv`, `correlaciones_pre_post.csv`, `figuras/` e `informe.md` |

El notebook se distribuye sin salidas incrustadas. Al ejecutarlo reúne cinco diagnósticos gráficos sobre comparabilidad, intervalos individuales, incertidumbre frente a error, soporte y distribuciones pre y post. También presenta la selección, la cobertura y el aporte incremental. Cuando faltan datos, explica el motivo. GitHub Actions comprueba las tablas y las figuras de los seis objetivos y publica el agregado `comparacion-seis-objetivos`. Los archivos por cultivo se generan en la carpeta local del objetivo. [Flujo de verificación](.github/workflows/verificar.yml)
