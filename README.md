# IPre · ¿Cuándo se puede estimar un metabolito de *E. coli*?

El proyecto reconstruye concentraciones intracelulares faltantes de Ishii a partir de mediciones disponibles en el mismo cultivo. Pregunta qué predictores aportan, cuándo ayuda incorporar condiciones de Gerosa y cuándo es preferible dejar una celda vacía. Se evalúa la capacidad predictiva ocultando mediciones originales antes de aplicar una regla a no detecciones reales.

**Entrada principal:** [notebook ejecutado: el recorrido del fumarato](notebooks/analisis.ipynb). Sigue dos casos: una concentración conocida que se oculta en KO17 para medir el error y una no detección real en KO04. [Método y diagrama de decisión](METODO.md) · [validación externa](resultados/estudio/README.md) · [aplicación y cobertura por objetivo](resultados/final/README.md).

## Qué se puede concluir

| Resultado | Evidencia | Interpretación |
|---|---|---|
| ¿Añadir Gerosa mejora el error? | En 2.655 celdas respondidas por ambos escenarios, MAE de 0,2045 mM con Ishii y 0,2012 mM con Ishii + MMC2. B mejoró en dos de cinco bloques. | Se decide por objetivo. El escenario B se recomienda para ADP y AMP cíclico; solo una imputación real necesitó B. |
| ¿Aportan las proteínas? | En las mismas 561 consultas, el modelo simple metabólico obtuvo 0,2062 mM de MAE frente a 0,2441 del panel metabólico + proteico exploratorio. | Las corridas proteicas tienen escaso solapamiento. Ninguna regla que acabó completando huecos usó proteínas. Esto no descarta asociación biológica. |
| ¿Cuánto se completó? | 123 de 3.624 candidatas en 30 cultivos: 92 estimaciones específicas y 31 sustituciones por mediana, correspondientes a 25 señales. | Las 4.206 mediciones intracelulares originales siguen intactas. La cobertura sobre candidatos es 3,39 %; sobre los 13.164 faltantes iniciales, 0,93 %. |
| ¿Cómo afecta el resultado a la distribución? | Para fumarato: 23 mediciones + 7 estimaciones. La media pasó de 0,05927 a 0,05961 mM; la SD de 0,02175 a 0,01991 mM. | En 20 de las 25 señales modificadas bajó la SD. Cuatro predicciones quedan fuera del rango observado; se conservan marcadas y se comparan los resultados con y sin ellas. |

![Fumarato antes y después; sensibilidad de la dispersión a las cuatro estimaciones marcadas](resultados/final/sensibilidad.png)

## Cómo funciona

1. **Matriz y fuentes.** Las filas son 34 cultivos de Ishii (30 principales y cuatro WT de otras diluciones) y ocho condiciones estacionarias de Gerosa (MMC2). Las 1.750 columnas comparables distinguen analito, ensayo y, para proteínas y ARNm, serie instrumental. El análisis de asociaciones añade dos covariables experimentales. Las bases SQLite se abren en modo de lectura; el libro Ishii aporta ensayos complementarios. Solo 20 pares intracelulares tienen identidad documentada para compartir columna. Nunca se empareja un cultivo de Ishii con uno de Gerosa.
2. **Unidades y escala de entrenamiento.** Las concentraciones de Ishii están en mM. En Gerosa se divide la medición publicada en µmol/g de peso seco por 2,3 mL/g para obtener mM. Se aplica ln a concentraciones y abundancias positivas: las diferencias pasan a representar razones y la inversión recupera unidades interpretables. No se añade pseudoconteo. Flujos y tasas conservan el signo. StandardScaler se ajusta por columna solo en entrenamiento; no elimina diferencias entre técnicas o condiciones.
3. **Asociaciones y predictores.** Spearman usa observaciones emparejadas. Para cada par se conserva el número de observaciones por fuente; un coeficiente alto con pocos pares es evidencia débil. El mapa global es descriptivo. Dentro de cada partición se repite la selección según correlación, soporte, disponibilidad en Ishii y redundancia. La comparación se hace entre paneles metabólicos, proteicos, mixtos y con otras variables.
4. **Modelos y validación.** Se evalúan regresiones simples y múltiples, mediana, KNN3 e iterativo con Bayesian Ridge. Las pruebas son individuales sobre 4.206 concentraciones positivas de los 30 cultivos principales. Cinco bloques externos separan perturbaciones completas; tres internos seleccionan las opciones. A entrena con Ishii y B añade MMC2, manteniendo las mismas verdades. Se comparan error en mM, sesgo, cobertura, estabilidad entre grupos y error en celdas comunes.
5. **Aplicación y abstención.** Solo se consideran no detecciones autorizadas en los 30 cultivos, con identidad admisible y modelo validado. El catálogo fija el orden, se comprueba el soporte disponible y se exige un intervalo empírico admisible. La predicción central se recupera como exp(media_log + escala_log × z). No se encadenan imputaciones. Una mediana queda identificada como sustitución general. Para cada ausencia registrada se guarda la estimación trazable o el motivo de abstención.

![Disponibilidad por muestra y serie](resultados/disponibilidad.png)

## Reproducir desde una copia limpia

Con **Python 3.12**, desde la raíz del repositorio, crear un entorno virtual y activarlo. En Windows PowerShell se activa con `.venv\Scripts\Activate.ps1`; en Linux/macOS con `source .venv/bin/activate`.

    python -m venv .venv
    # Activar el entorno antes de instalar
    python -m pip install -r requirements.txt
    jupyter execute notebooks/analisis.ipynb --inplace --timeout=1800
    python -m unittest discover -s tests

También se puede abrir el notebook en VS Code o Jupyter y elegir el intérprete del entorno. El notebook reconstruye cada etapa si falta su producto local. Tras cambiar fuentes, parámetros o código, fijar **recalcular = True** en la primera celda. Para ejecutar sin notebook, los comandos equivalentes son:

    python -m ipre
    python -m ipre.estudio
    python -m ipre.completar

## Dónde está cada componente

| Ruta | Contenido |
|---|---|
| data/, sources/, auditoria/ | Bases SQLite, fuentes experimentales, evidencia de unidades, metadatos y homologación. |
| ipre/matriz.py, transformar.py, __main__.py | Integración, máscaras, transformación directa e inversa y salidas de preparación. |
| ipre/asociaciones.py, regresiones.py, referencias.py | Spearman y soporte, ajuste de regresiones y métodos de referencia. |
| ipre/estudio.py, informe_estudio.py | Validación agrupada, evaluación pareada y catálogo de reglas. |
| ipre/completar.py, comparar_final.py | Aplicación, trazabilidad y comparación antes/después, incluidos los valores fuera de rango. |
| resultados/, resultados/estudio/, resultados/final/ | Resúmenes publicados. Al ejecutar se generan además matrices, registros individuales, estadísticas y figuras. En final/, matriz_final.csv.gz conserva las unidades de cada serie; procedencia_final.csv.gz indica observación, tipo de imputación o causa de ausencia. |
| notebooks/analisis.ipynb, tests/ | Único notebook y pruebas de integridad, validación, elección de atributos y aplicación. |

## Límites de interpretación

La validación simula ocultamiento de una medición positiva. Una no detección experimental puede depender de la concentración, y no hay un límite de detección cuantificado para convertirla en un valor. En validación externa, los intervalos nominales del 90 % cubrieron el 89,68 % de las respuestas de A y el 89,52 % de B. No conocemos la cobertura real en los huecos sin medición. La decisión definitiva por objetivo requeriría otra cohorte para validarse de forma independiente. Los valores imputados no son réplicas experimentales y sus correlaciones pueden reflejar el propio modelo.
