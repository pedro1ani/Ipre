# IPre · Qué datos ayudan a estimar concentraciones de metabolitos

La pregunta del proyecto es **cuándo una medición adicional ayuda a estimar un metabolito en un cultivo de *Escherichia coli***. Para contestarla, se ocultan concentraciones conocidas de Ishii, se predicen sin usar el cultivo ni su grupo para entrenar y se compara la predicción con la medición original. Solo después se aplica la regla a los huecos reales. Todas las concentraciones se conservan en **mM**.

| Empiece aquí | Pregunta que responde |
| --- | --- |
| [07 · Qué datos ayudan a estimar un metabolito](notebooks/07_imputation.ipynb) | ¿Cómo elegir tres predictores? ¿Cuándo conviene reducir el panel metabólico o añadir proteínas medidas? PEP y succinato son los ejemplos de entrada. |
| [08 · Cuándo se acepta una imputación](notebooks/08_validation.ipynb) | ¿Qué error tiene la regla en cultivos apartados? ¿Cuándo usa datos del cultivo, recurre a la mediana o deja el hueco pendiente? |

Ambos cuadernos se pueden ejecutar con los [resúmenes que acompañan al repositorio](docs/resultados/). Para investigar una casilla o un objetivo diferente, se puede abrir el detalle de una ejecución propia. La [guía del protocolo](docs/protocolo_imputacion.md) explica cada comparación y dónde encontrar sus resultados.

## Qué se observa en Ishii

Ishii aporta **30 cultivos, 135 objetivos y 3.402 mediciones originales**; los cultivos se agrupan en 25 perturbaciones. Con los mismos 3.053 valores ocultos en ambos diseños externos, **KNN con tres metabolitos elegidos por Spearman ponderado** obtuvo un MAE de **0,163 mM** al apartar perturbaciones y **0,247 mM** al apartar series. Con tres metabolitos al azar de igual disponibilidad, los MAE fueron **0,230** y **0,305 mM**. Son promedios por perturbación; este contraste decide cómo elegir tres variables, no cuántas usar.

![Error al seleccionar tres metabolitos para KNN](docs/seleccion_tres.png)

**El aporte de las proteínas depende de la condición de prueba.** Al agregar hasta tres proteínas al mismo panel metabólico, siete combinaciones objetivo–método mostraron menor error respaldado al apartar series, y ninguna al apartar perturbaciones (perfil completo `todos`). Cuando ambos modelos se reajustaron sobre los mismos cultivos admisibles, quedaron cinco y cero, respectivamente. La evidencia por objetivo, el intervalo de la diferencia y las casillas que pierde cada método se consultan en el 07.

| Decisión sobre los 648 huecos reales | Casillas | Qué representa |
| --- | ---: | --- |
| Estimación con datos del cultivo | 93 | Usa otros metabolitos visibles. Ninguna estimación real utilizó proteínas en esta cohorte. |
| Sustitución por mediana | 63 | Valor de referencia aprendido de otros cultivos; no es una medición ni una estimación específica del cultivo. |
| Pendiente | 492 | La evidencia o la precisión no bastaron para escribir una concentración. |

Las 3.402 mediciones originales permanecen intactas. La regla no supera de manera consistente al KNN fijo en las mismas casillas. Sus intervalos nominales del 90 % contuvieron el **90,3 %** de las mediciones con intervalo al apartar perturbaciones y el **81,5 %** al apartar series. Los bloques ya han sido estudiados; una cohorte o serie nueva serviría para una confirmación independiente.

![Disponibilidad y calibración externa de los intervalos](docs/validacion_regla.png)

## Ejecutar o reproducir

Desde la raíz, con Python **3.12.14** y un entorno virtual:

```bash
python -m pip install -r requirements.txt
python -m fase3 estudiar
python -m fase3 imputar
```

`estudiar` lee las fuentes, reproduce el control, compara los modelos en las máscaras y congela las reglas. `imputar` verifica ese estudio y completa únicamente las casillas permitidas. Las tablas se crean en `salida_protocolo/aporte_datos/` y el paquete completo en `salida_protocolo/IPre_aporte_datos_resultados.zip`. Se puede elegir otra carpeta base con `IPRE_DETALLE`, o limitar el paralelismo con `--procesos 2`.

La [base SQLite en mM](data/concentraciones_mM.db) es la fuente de concentraciones. Los [archivos originales](sources/) y la [auditoría](auditoria/) conservan las identidades, unidades y filas analíticas. Esta regla utiliza los datos de Ishii. La comparación con las ocho condiciones auxiliares de Gerosa y el estudio de flujos son extensiones separadas. Los [cuadernos 01–06](notebooks/README.md), el [cuaderno de preparación y análisis exploratorio](01_auditoria_preparacion.ipynb), el [estudio de estrategias de imputación](02_imputacion_evaluacion.ipynb) y los estudios de [metabolitos](fase1/README.md) y [proteínas](fase2/README.md) documentan los análisis de respaldo.
