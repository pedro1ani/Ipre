# IPre · Matriz multiómica de *E. coli*

¿Qué información estaba disponible en el mismo cultivo cuando se midió un metabolito? El repositorio construye la matriz para estudiar si esa información ayuda a predecir una concentración faltante. **El proyecto integra las fuentes, estudia asociaciones y evalúa reglas de imputación sobre mediciones conocidas.** Las mediciones originales se conservan intactas. Una matriz separada contiene las imputaciones autorizadas.

[Cuaderno principal](notebooks/analisis.ipynb) · [Auditoría y decisiones por archivo](auditoria/README.md) · [Resúmenes de disponibilidad](resultados/)

## Unidad experimental

Las filas reúnen **34 cultivos de Ishii** (30 principales y 4 WT con otras diluciones) y **8 condiciones estacionarias de Gerosa** (MMC2). Una condición de Gerosa no es una réplica de un cultivo Ishii. El protocolo, el grupo, la serie técnica y la condición se conservan. Para proteína y ARNm cada columna identifica el analito y la serie instrumental. Así, cinco corridas proteicas de RF03 ocupan cinco conjuntos de columnas de la misma fila.

- Ishii: 579 señales intracelulares y 8 extracelulares; 67 proteínas × 6 series, 85 transcritos × 7 series. Los recuentos de columnas no representan moléculas distintas. Flujos absolutos, flujos relativos, coeficientes de intercambio y tasas figuran por separado.
- Gerosa: 43 señales intracelulares, 35 flujos y 6 variables fisiológicas. **158 mediciones en 20 correspondencias** amplían el panel compartido. No hay proteína cuantificada homologable a Ishii. Es aporte de datos; su beneficio predictivo no se ha probado.
- La matriz original conserva unidades publicadas. En la comparable los metabolitos están en mM: para MMC2 se divide µmol/g de peso seco por 2,3 mL/g; para Ishii no se modifica el valor. Solo los 20 pares documentados comparten columna. El detalle de trazabilidad identifica registro SQL u hoja y celda.

![Disponibilidad por muestra y serie](resultados/disponibilidad.png)

## Faltantes

La matriz comparable contiene 42 × 1.750 posiciones. La máscara distingue no detección sin límite cuantificado, cuantificación no fiable, señal fuera del diseño de la fuente y ausencia de corrida o registro. Un cero publicado **es observado**. Hay 4.061 posiciones Ishii con no detección inespecífica y algún valor positivo del mismo analito en esa fuente. Es un inventario preliminar que incluye señales nominales o compuestas: **no es permiso para imputar ni prueba de ausencia aleatoria**. No se rellenan datos censurados ni se supone un límite analítico. Gerosa conserva dos cuantificaciones no fiables y no aporta candidatos bajo esta definición.

## Transformación y validación

Se calcula ln del valor positivo en su unidad comparable y después se ajusta StandardScaler por columna. Los flujos (incluidos reversibles), tasas, coeficientes y metadatos se conservan fuera de la transformación. Ceros y negativos permanecen documentados; no reciben pseudoconteo. Las columnas sin dos valores positivos distintos en entrenamiento no se estandarizan. La matriz original permite recuperar incluso valores para los que no existe log o escala.

El escalador es común **solo dentro de una serie comparable**. Ajustar por fuente una media y desviación diferentes absorbería diferencias fisiológicas que no podemos separar de un sesgo instrumental sin experimentos puente. La estandarización conjunta tampoco corrige el sesgo. Comparar estrategias por fuente requiere validación predictiva posterior. La inversa es exp(z·escala + media); para volver de mM a la unidad de Gerosa se multiplica por 2,3.

La matriz z descriptiva y sus parámetros usan las 42 filas **solo para exploración**. Para validar, se parte de la matriz comparable: se separan grupos, se enmascara la consulta y se ajusta el escalador solo en entrenamiento. El notebook lo demuestra con un PEP conocido. La selección y la evaluación deberán repetirse dentro de cada partición futura.

![Distribuciones de PEP y succinato](resultados/transformaciones.png)

## Ejecutar

Las matrices, máscaras, diccionario, parámetros y trazabilidad por muestra se generan localmente en resultados/. GitHub conserva los resúmenes y gráficos.

Desde la raíz, con Python 3.12 o 3.13:

    python -m pip install -r requirements.txt
    python -m unittest discover -s tests
    python -m ipre

- ipre/matriz.py: SQLite en modo de solo lectura, ensayos complementarios del libro Ishii y homologación.
- ipre/transformar.py: log, escala, inversión y particiones sin fuga.
- ipre/referencias.py: mediana, KNN (3 vecinos) e iterativo con Bayesian Ridge como controles para la comparación futura.
- ipre/__main__.py: genera matrices, máscaras, parámetros, inventarios y figuras. El manifiesto de ejecución registra versiones y huellas de las entradas.
- notebooks/analisis.ipynb: único recorrido interactivo; reutiliza los módulos del proyecto.


## Estudiar predictores y validar modelos

[Protocolo y diagrama de decisión](METODO.md) · [Métricas globales](resultados/estudio/global.csv) · [Decisión por objetivo](resultados/estudio/decision_por_objetivo.csv) · [Resultados interpretados](resultados/estudio/README.md)

    python -m ipre.estudio

El estudio se reconstruye desde las fuentes y escribe en resultados/estudio/. El detalle por cultivo, las matrices de Spearman y los residuos se generan localmente. El cuaderno permite leer los resultados sin repetir el entrenamiento.


## Aplicar el catálogo a los huecos reales

Después de ejecutar la preparación y el estudio, ejecutar **python -m ipre.completar**. [Resultados, comparación pre/post y límites del bloque 7](resultados/final/README.md) · [Cobertura por metabolito](resultados/final/cobertura.csv). La copia final distingue mediciones, estimaciones específicas y sustituciones generales.
