# IPre · Cómo estimar una concentración que falta en un cultivo de *E. coli*

Imagina que un laboratorio mide varias sustancias dentro de un cultivo bacteriano. Conoce la concentración de casi todas, pero le falta una: la de **fosfoenolpiruvato (PEP)**. ¿Puede usar las demás mediciones del cultivo para estimarla? ¿Cómo sabría si confiar en el resultado?

Este proyecto estudia esas dos preguntas con datos experimentales de *Escherichia coli*. **Imputar** significa estimar un dato que falta. La meta es determinar **qué mediciones sirven para estimar cada metabolito, en qué condiciones y cuándo conviene dejar el dato pendiente**.

**Para revisar el proyecto sin instalar nada:** empieza por el [cuaderno 07: qué datos ayudan a predecir](notebooks/07_imputation.ipynb) y sigue con el [cuaderno 08: cómo se valida y decide una imputación](notebooks/08_validation.ipynb). Un *notebook* o cuaderno reúne explicaciones y código en orden de lectura. Las figuras y los resultados principales también están en esta página.

## 1. ¿Qué hay en la base de datos?

Un **metabolito** es una sustancia que participa en el metabolismo, como el PEP o el succinato. Su **concentración intracelular** indica cuánta sustancia hay por volumen dentro de las células. Aquí se expresa en **milimolar (mM)**: un milimol por litro.

La matriz de Ishii se lee como una planilla: **cada fila representa un cultivo, cada columna una señal de metabolito y cada casilla una concentración**. Hay 30 cultivos y 135 columnas: de las 4.050 casillas posibles, **3.402 contienen mediciones y 648 están vacías**. Una casilla vacía no significa que la concentración sea cero. Los registros de origen permiten consultar qué se midió, con qué protocolo y de qué celda del archivo experimental proviene el valor.

Cuando falta PEP, PEP es el **objetivo**. Las otras mediciones que el método puede consultar son sus **predictores**. Si en otro cultivo falta succinato y sí se midió PEP, este último puede pasar a ser predictor. También se evalúan proteínas medidas en esos mismos cultivos. El estudio de Gerosa es otra fuente experimental: sus concentraciones se conservan en mM, pero sus ocho condiciones de MMC2 **no forman parte del entrenamiento de la regla descrita aquí**.

## 2. ¿Cómo se evalúa una estimación si el valor real falta?

Sobre un hueco real no se puede calcular el error: nadie conoce la respuesta. Por eso la evaluación comienza con casillas que **sí** tienen una medición.

1. **Apartar cultivos.** Se reserva un grupo para la prueba. Los otros cultivos forman el *entrenamiento*: son los ejemplos de los que aprende el método.
2. **Ocultar una respuesta conocida.** Por ejemplo, se esconde el PEP de un cultivo reservado. Esto se llama aplicar una *máscara*. También se prueban máscaras que ocultan varios metabolitos a la vez, porque en la práctica puede faltar más de una medición.
3. **Elegir y ajustar solo con el entrenamiento.** Dentro de esos datos se hacen tres particiones internas para seleccionar predictores, comparar métodos y establecer cuánto error cabe esperar. Si hay que poner predictores de escalas distintas en una escala comparable, se calcula esa transformación solo con el entrenamiento.
4. **Predecir y revelar.** Se estima el valor oculto usando únicamente las mediciones permitidas. Después se revela la medición original y se calcula el error. La prueba se repite rotando cinco bloques externos para que distintos cultivos queden apartados.

Se usan dos formas de apartar cultivos. Por **perturbación** se excluye el grupo de una misma intervención experimental; así se pregunta si el modelo funciona frente a una perturbación que no vio. Por **serie analítica** se aparta una serie completa de mediciones; así se comprueba si el resultado se sostiene al cambiar de serie. Los métodos reciben las mismas máscaras en cada prueba.

**Ejemplo real:** en el piloto de PEP se ocultó una medición de **0,0616 mM**. La regla estimó **0,07485 mM**: sobreestimó la concentración en **0,01325 mM**. Este ejemplo enseña a leer una predicción individual; para juzgar el método se necesitan los errores de muchos cultivos. La medición de PEP original se conserva intacta.

## 3. ¿De dónde sale el número que predice cada método?

| Método | Qué hace cuando falta PEP |
| --- | --- |
| **Mediana** | Ordena las concentraciones conocidas de PEP en el entrenamiento y toma el valor central. Sirve de referencia y no utiliza mediciones específicas del cultivo consultado. |
| **KNN, o vecinos más cercanos** | Busca tres cultivos de entrenamiento que se parezcan al consultado en los predictores visibles y tengan PEP medido. Usa los valores de PEP de esos vecinos. Importa tanto qué variables definen el parecido como si existen suficientes vecinos. |
| **Regresión lineal** | Aprende una ecuación que relaciona PEP con otros predictores. Solo se usa cuando hay suficientes observaciones para ajustar esa ecuación. |
| **Regresión bayesiana (Bayesian Ridge)** | Ajusta una ecuación parecida, pero limita la magnitud de sus coeficientes para estabilizar el ajuste cuando hay pocos datos o predictores similares. |
| **Imputación iterativa** | Empieza con valores provisionales y estima una columna a partir de las demás en rondas sucesivas. Su exactitud se comprueba con las mediciones ocultas. |

## 4. ¿Cómo se comprueba si unos datos aportan más que otros?

El [cuaderno 07](notebooks/07_imputation.ipynb) separa tres preguntas que podrían confundirse:

- **Si se van a usar tres metabolitos, ¿cuáles elegir?** Se compara KNN con tres predictores elegidos mediante **Spearman** frente a 40 paneles aleatorios de tres con igual disponibilidad de pares. Spearman mide si dos variables tienden a subir o bajar juntas en el orden de los cultivos. El proyecto usa la magnitud de esa asociación y la pondera por la fracción de mediciones del objetivo en que también se observó el predictor. Así, una relación basada en muy pocos pares recibe menos peso. Los **tres predictores** son columnas; los **tres vecinos** de KNN son cultivos.
- **¿Es mejor limitarse a tres?** Se compara el panel seleccionado con **todos los metabolitos elegibles**, manteniendo el método. Un predictor es elegible cuando el entrenamiento contiene suficientes mediciones y variación para evaluarlo. Ganarle a tres predictores al azar no demuestra que tres sean mejores que todos.
- **¿Sirve añadir proteínas?** Se mantienen los mismos metabolitos y se añaden hasta tres proteínas medidas. Si exigir proteínas deja fuera cultivos, se repite la comparación entrenando ambos modelos sobre las mismas filas. Así se distingue el efecto de añadir información del efecto de perder ejemplos de entrenamiento.

**Resultado con KNN:** sobre las mismas **3.053 mediciones** disponibles para la comparación individual en ambos diseños, el error absoluto medio por perturbación fue **0,163 mM** con Spearman frente a **0,230 mM** al azar cuando se apartaron perturbaciones. Al apartar series fue **0,247 frente a 0,305 mM**. Un valor menor indica que las predicciones quedaron, en promedio, más cerca de las mediciones.

![Error con tres predictores elegidos por Spearman o al azar en ambos diseños de validación](docs/seleccion_tres.png)

**Resultado con proteínas:** al reunir los perfiles de mediciones visibles, siete combinaciones de metabolito y método mostraron una reducción de error con respaldo estadístico al apartar series; ninguna la mostró al apartar perturbaciones. Al repetir la comparación con los mismos cultivos de entrenamiento quedaron cinco y cero, respectivamente. Esto identifica situaciones que merecen estudio; no demuestra una ventaja general de añadir proteínas.

## 5. ¿Cuándo se acepta un valor para un hueco real?

El [cuaderno 08](notebooks/08_validation.ipynb) pasa de comparar métodos a tomar una decisión por casilla. La regla examina qué predictores están visibles, si el método funcionó en situaciones comparables durante la validación interna y si puede emitir un intervalo suficientemente preciso. Si añade datos a un método que ya respondía, debe demostrar ventaja en las mismas mediciones. Si permite responder donde el método de referencia se abstenía, se evalúa esa situación por separado frente a la mediana.

El **intervalo de predicción** da un rango alrededor de la estimación. Su amplitud se calcula a partir de los errores internos por perturbación. Si faltan grupos para calibrarlo o si el rango es demasiado amplio en relación con la variación del objetivo, la regla prueba otra opción validada o deja el hueco pendiente. Los umbrales y el cálculo exacto están en la [guía del protocolo](docs/protocolo_imputacion.md).

| Qué ocurrió en los 648 huecos reales | Casillas | Cómo interpretar el resultado |
| --- | ---: | --- |
| **Estimación específica del cultivo** | 93 | Se usaron otros metabolitos visibles de ese cultivo. Ninguna de estas estimaciones utilizó proteínas. |
| **Sustitución general por la mediana** | 63 | Se escribió un valor central aprendido de otros cultivos. Debe distinguirse de una predicción basada en datos del propio cultivo. |
| **Pendiente** | 492 | No hubo una opción con respaldo y precisión suficientes. No se escribió una concentración. |

Las **3.402 mediciones originales se conservan**. Para analizar la matriz resultante se puede distinguir siempre qué valores se midieron, cuáles se estimaron y cuáles son medianas.

## 6. Cómo leer los errores y los porcentajes

**Error absoluto medio (MAE):** distancia media entre predicción y medición, sin importar si el método se pasó o se quedó corto. Se expresa en mM. Para comparar dos métodos, conviene mirar primero el MAE sobre las **mismas casillas**: un método que solo responde en los casos fáciles podría parecer mejor si se comparan promedios de casillas diferentes. La regla de elección no superó de forma consistente a usar KNN fijo en las casillas comunes.

**Disponibilidad y calibración tienen denominadores distintos.** Al apartar series, la regla emitió una predicción con intervalo en **1.969 de 3.402 intentos (57,9 %)**. Entre los intervalos emitidos, **81,5 %** contenían la medición original. El primero indica cuántas veces respondió; el segundo, cuántas veces su rango incluyó el valor medido. El objetivo nominal era 90 %. Al apartar perturbaciones el acierto fue 90,3 %, pero al apartar series quedó por debajo del objetivo. Una serie o cohorte nueva permitiría comprobar si ese comportamiento se repite.

![Porcentaje de intentos con predicción y porcentaje de intervalos que contienen la medición](docs/validacion_regla.png)

## 7. Dónde mirar y cómo reproducir el estudio

| Si quieres… | Abre… |
| --- | --- |
| Entender o presentar el resultado | [07 · Qué datos ayudan](notebooks/07_imputation.ipynb) y [08 · Cuándo imputar](notebooks/08_validation.ipynb), en ese orden. |
| Ver los números sin ejecutar Python | [Resumen de los 648 huecos](docs/resultados/huecos.csv), [validación en casillas comunes](docs/resultados/validacion_pareada.csv) y [comparaciones de PEP y succinato](docs/resultados/pilotos.csv). |
| Rastrear la procedencia de los datos | [Base SQLite en mM](data/concentraciones_mM.db), [archivos experimentales](sources/) y [auditoría](auditoria/). SQLite guarda las tablas en un solo archivo consultable. |
| Revisar métodos y estudios de respaldo | [Protocolo detallado](docs/protocolo_imputacion.md), [índice de cuadernos](notebooks/README.md), [selección de metabolitos](fase1/README.md) y [estudio de proteínas](fase2/README.md). |

Para **recalcular** los resultados, descarga el repositorio y abre una terminal en la carpeta que contiene este README y `requirements.txt`. Usa Python **3.12.14**. Para crear un entorno aislado, ejecuta `python -m venv .venv` y actívalo con `.\.venv\Scripts\Activate.ps1` en PowerShell o `source .venv/bin/activate` en macOS/Linux. Después ejecuta, en orden:

```bash
python -m pip install -r requirements.txt
python -m fase3 estudiar
python -m fase3 imputar
```

**`estudiar`** prepara los datos, oculta mediciones conocidas, compara modelos y guarda la regla validada. **`imputar`** comprueba que los datos, el código y el estudio corresponden entre sí antes de aplicar esa regla a los huecos reales. En Jupyter selecciona el mismo entorno de Python y ejecuta el cuaderno de arriba abajo.

Los resultados se escriben en `salida_protocolo/aporte_datos/`. Empieza por `trazabilidad_piloto.csv` para seguir una medición desde la fuente hasta su predicción, por `aporte_por_objetivo.csv` para comparar alternativas y por `final_imputations.csv` para consultar la decisión de cada hueco. La matriz de salida es `matriz_final_mM.csv`; la observada se conserva en `matriz_observada_mM.csv`. El paquete completo se genera en `salida_protocolo/IPre_aporte_datos_resultados.zip`.
