# IPre · Aporte de metabolitos y proteínas a la imputación de concentraciones en *E. coli*

**¿Para qué metabolitos, y bajo qué condiciones experimentales, añadir información mejora una imputación?** El proyecto evalúa tres decisiones: qué metabolitos usar como predictores, cuándo incorporar proteínas del mismo cultivo y cuándo la evidencia justifica una estimación específica en lugar de una mediana o una abstención. El producto principal es una **regla por objetivo y perfil de datos visibles**. La matriz imputada es su aplicación a Ishii.

El [cuaderno 07](notebooks/07_imputation.ipynb) presenta los experimentos sobre el aporte de los predictores. El [cuaderno 08](notebooks/08_validation.ipynb) evalúa la regla en cultivos apartados y sigue sus decisiones hasta los huecos reales. Ambos se pueden consultar con los [resúmenes publicados](docs/resultados/) sin repetir el entrenamiento.

## Datos y alcance

La matriz principal reúne **30 cultivos de Ishii, 25 grupos de perturbación y 135 señales metabólicas**: 3.402 concentraciones observadas y 648 ausencias. Se dispone además de 67 columnas de proteínas candidatas; cuáles pueden utilizarse depende de su cobertura emparejada con cada objetivo dentro del entrenamiento. La unidad experimental es el cultivo. Una proteína añade una variable a esa fila, no una observación independiente.

![Selección de señales de Ishii desde el inventario analítico hasta el panel incluido](docs/panel_ishii.png)

Las concentraciones se conservan en **mM**. El escalamiento que requieren los modelos se ajusta solo con el entrenamiento, sin logaritmos ni cocientes respecto de Gerosa. La [base SQLite](data/concentraciones_mM.db), las [fuentes](sources/) y la [auditoría](auditoria/) conservan la identidad analítica, el protocolo y la celda original. Una señal de Ishii puede ser predictiva dentro de ese estudio sin que exista una homologación química inequívoca con Gerosa. Las ocho condiciones de MMC2 se reservan para estudiar por separado el aporte de **más cultivos**; no intervienen en los resultados siguientes.

## Preguntas y comparaciones

| Pregunta | Diseño del contraste | Interpretación |
| --- | --- | --- |
| Si KNN utiliza tres predictores, ¿importa cuáles se eligen? | Tres metabolitos seleccionados por Spearman ponderado frente a 40 paneles aleatorios de tres. Cada sorteo reproduce los tres conteos de pares observados con el objetivo. KNN usa tres vecinos en ambos brazos. | Aísla la elección de columnas respecto del tamaño del panel y de la disponibilidad marginal de pares. Se promedian los **errores** de los paneles aleatorios; no se combinan sus predicciones. |
| ¿Conviene reducir el panel metabólico? | M1, hasta tres metabolitos seleccionados, frente a M0, todos los metabolitos elegibles. Se mantienen el objetivo, el método y la máscara. | Mide el efecto conjunto de seleccionar y reducir la dimensión. Una ventaja frente a tres predictores aleatorios no responde esta pregunta. |
| ¿Qué aportan las proteínas más allá de los metabolitos? | M5 añade hasta tres proteínas medidas al panel de M1. Si exigir proteínas restringe el entrenamiento, se reajustan el modelo mixto y el metabólico con los mismos cultivos admisibles. | Separa el aporte de las proteínas del efecto de perder filas. M6 frente a M5 evalúa además el coste de rechazar consultas fuera del dominio proteico de entrenamiento. |
| ¿Conviene aplicar una regla por objetivo? | Regla frente a KNN fijo y mediana, en las mismas mediciones externas. Se cuentan por separado las casillas exclusivas de cada alternativa. | Determina si cambia la precisión donde ambos responden y si las respuestas adicionales tienen respaldo. Una abstención no tiene un error numérico. |

La selección metabólica ordena cada predictor por **|ρ de Spearman| × pares observados / observaciones del objetivo**, calculado en el entrenamiento. Así, una correlación alta basada en pocos pares pierde prioridad. El puntaje ordena atributos; no es un coeficiente de regresión ni evidencia de causalidad. M2 y M3 estudian proteínas solas, y M4 usa el panel mixto amplio. Sobre estos paneles se comparan KNN, regresión lineal, Bayesian Ridge e imputación iterativa; la mediana constituye el control sin información específica del cultivo.

## Validación y criterio de decisión

1. **Evaluación externa.** Se apartan cinco bloques por perturbación y, en otro diseño, cinco por serie analítica. Las verdades son exclusivamente mediciones originales de Ishii. Se enmascara el objetivo solo o junto con acompañantes según patrones de faltantes observados en el entrenamiento. Todos los métodos reciben los mismos eventos.
2. **Selección interna.** Dentro de cada entrenamiento externo se emplean tres particiones agrupadas por perturbación. Allí se determinan elegibilidad, predictores, escalas, ajustes y reglas. El perfil describe qué anclas —fumarato, PEP, S7P y succinato, salvo el objetivo— siguen visibles. Los resultados externos nunca autorizan retroactivamente una alternativa.
3. **Evidencia de aporte.** Cuando el comparador responde, se exige ventaja en las mismas máscaras: al menos diez cultivos y cinco perturbaciones comunes, cobertura de al menos el 70 % de los cultivos de referencia, mejora en dos bloques internos y ganancia media superior a un error estándar entre perturbaciones. Cuando el comparador se abstiene, la alternativa debe justificarse frente a la mediana **en esa región de extensión**. Las condiciones específicas de dominio y respaldo se detallan en el [protocolo](docs/protocolo_imputacion.md).
4. **Incertidumbre y aplicación.** Los errores internos fuera de muestra calibran un intervalo nominal del 90 % usando el máximo error absoluto de cada perturbación. Se necesitan al menos nueve grupos; un radio mayor que dos IQR del objetivo en entrenamiento impide aceptar la estimación. Este radio empírico es distinto de la desviación predictiva de Bayesian Ridge. Al imputar una ausencia real se excluye el grupo del cultivo y se verifica que el tipo de ausencia sea admisible.

La métrica principal es el **MAE en mM sobre casillas comunes**. Se informan además RMSE, sesgo, error relativo al IQR, cobertura y amplitud y acierto de los intervalos. Una casilla puede aparecer en varias máscaras: sus resultados se promedian antes de agregar por perturbación. Para los contrastes por objetivo se remuestrean grupos para estimar la incertidumbre del cambio de MAE, se aplica una prueba bilateral de cambio de signo y se ajustan comparaciones múltiples entre objetivos mediante Benjamini–Hochberg. La [tabla pareada](docs/resultados/validacion_pareada.csv) distingue el promedio por casilla del promedio por grupo.

## Qué muestran los resultados

**Selección de tres metabolitos.** En 3.053 mediciones comunes a ambos diseños, el MAE medio por perturbación fue **0,163 mM con Spearman frente a 0,230 mM al azar** al apartar perturbaciones, y **0,247 frente a 0,305 mM** al apartar series. La comparación principal exige respuesta de al menos 32 de los 40 sorteos; se incluye una sensibilidad que exige los 40. Este resultado respalda la elección informada de tres predictores de KNN, no un tamaño óptimo universal.

![MAE de KNN con tres predictores elegidos por Spearman o al azar](docs/seleccion_tres.png)

**Proteínas.** En el análisis que reúne todos los perfiles de visibilidad, siete combinaciones objetivo–método mostraron una reducción de error respaldada al apartar series y ninguna al apartar perturbaciones. Al igualar los cultivos admisibles en ambos entrenamientos quedaron cinco y cero, respectivamente. Los [pilotos de PEP y succinato](docs/resultados/pilotos.csv) permiten examinar por separado la magnitud del cambio, los grupos que lo respaldan y la cobertura que se pierde.

La figura muestra el cambio agregado de MAE al añadir proteínas al panel metabólico. Un valor negativo indica menor error. Las barras horizontales representan intervalos de confianza del 95 % por perturbación.

![Cambio de MAE al añadir proteínas para KNN, Bayesian Ridge e imputación iterativa](docs/aporte_proteinas.png)

**Regla frente a referencias fijas.** Cada fila compara los métodos en su propia intersección de casillas. Los MAE son promedios por casilla, en mM:

| Diseño externo | Comparador | Casillas comunes | MAE regla | MAE comparador |
| --- | --- | ---: | ---: | ---: |
| Perturbación | KNN fijo | 2.340 | 0,191 | 0,193 |
| Serie | KNN fijo | 1.944 | 0,377 | 0,359 |
| Perturbación | Mediana | 2.345 | 0,192 | 0,309 |
| Serie | Mediana | 1.969 | 0,373 | 0,416 |

La regla reduce el error frente a la mediana al apartar perturbaciones, pero **no demuestra una ventaja consistente frente a KNN fijo**. Su limitación más visible es la transferencia entre series: emitió 1.969 predicciones con intervalo en 3.402 intentos (57,9 % de disponibilidad); entre los intervalos emitidos, solo el **81,5 %** contuvo la medición, frente al **90,3 %** al apartar perturbaciones. La calibración nominal del 90 % no se sostiene por igual en los dos diseños.

![Disponibilidad de predicción y calibración de los intervalos por diseño](docs/validacion_regla.png)

**Aplicación a Ishii.** De los 648 huecos, **93** recibieron estimaciones basadas en mediciones del cultivo, **63** recibieron la mediana del entrenamiento y **492** quedaron pendientes. Ninguna de las 93 estimaciones específicas utilizó proteínas. Las 3.402 mediciones originales permanecen intactas. Los errores anteriores se conocen para mediciones enmascaradas, no para los huecos reales. Como los bloques de Ishii ya se han analizado, una serie o cohorte nueva sería la confirmación independiente.

![Huecos reales de Ishii por decisión final de la regla](docs/huecos_reales.png)

## Organización y reproducción

| Componente | Contenido |
| --- | --- |
| [Auditoría](auditoria/) y [preparación](protocolo/datos.py) | Reconstrucción de matrices, unidades, códigos de ausencia y vínculo con las filas analíticas. |
| [Diseño](fase3/diseno.py) y [experimentos](fase3/experimentos.py) | Paneles M0–M6, predictores admisibles por entrenamiento, máscaras y predicciones por objetivo. |
| [Aporte interno](fase3/aporte.py), [comparaciones externas](fase3/comparaciones.py) y [aplicación](fase3/aplicacion.py) | Evidencia que habilita cada alternativa, evaluación pareada y decisión sobre las ausencias reales. |
| [Cuadernos](notebooks/README.md) y [resultados públicos](docs/resultados/) | El 07 explica los contrastes; el 08 conecta validación, incertidumbre y aplicación. Los cuadernos 01–06 documentan auditoría, asociaciones, selección, integración proteica, regresiones y factibilidad. |

### Figuras de la presentación

Con las dependencias de `requirements.txt` instaladas, este comando dibuja los cinco PNG en `docs/` desde el [inventario de señales de Ishii](protocolo/resultados/inventario.csv) y las [tablas de resultados](docs/resultados/). Funciona en un clon limpio y tarda unos segundos.

```bash
python -m graficos_presentacion
```

El [flujo de GitHub Actions](https://github.com/pedro1ani/Ipre/actions/workflows/figuras-presentacion.yml) también genera las cinco imágenes y las reúne en la descarga `figuras-presentacion`. Se puede ejecutar manualmente y se activa cuando cambian las tablas o el código de las figuras.

### Ejecución del estudio

Desde la raíz del repositorio, con Python **3.12.14** y las dependencias fijadas:

```bash
python -m pip install -r requirements.txt
python -m fase3 estudiar
python -m fase3 imputar
python -m graficos_presentacion --estudio salida_protocolo/aporte_datos
```

`estudiar` reconstruye las matrices, verifica el control reproducible y guarda particiones, predicciones y reglas. `imputar` comprueba las firmas del estudio antes de aplicar esas reglas. En `salida_protocolo/aporte_datos/`, **`aporte_por_objetivo.csv`** responde qué información aportó en cada contraste; **`trazabilidad_piloto.csv`** enlaza la medición original con la predicción externa; y **`final_imputations.csv`** registra método, soporte, motivo e intervalo de cada hueco. Las matrices observada y final se conservan por separado. El paquete completo se genera en `salida_protocolo/IPre_aporte_datos_resultados.zip`.

El último comando actualiza las figuras de `docs/` y sus tablas de origen con esa ejecución. Para guardarlas aparte, añade `--destino ruta/a/las/figuras`. La gráfica de validación muestra las cuatro combinaciones de partición y patrón de ausencia. En el escenario de serie con patrón, la regla respondió en 205 de 1.455 intentos (14,1 %) y la cobertura empírica de los intervalos emitidos fue 83,5 %.
