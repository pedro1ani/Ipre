# Cómo se eligen los datos y el modelo

## Asociación (bloque 4)

La matriz exploratoria completa usa 42 filas y 1.752 variables: las 1.750 series integradas más peso seco y dilución de Ishii. Los enteros de serie no son variables cuantitativas. Concentraciones y abundancias positivas usan log natural; flujos, tasas y covariables experimentales conservan signo y escala física antes de estandarizar. Se usa un escalador por columna, común a las fuentes únicamente para los analitos homologados. El ajuste exploratorio con todas las filas nunca alimenta la validación. Sobre los mismos pares, dos transformaciones crecientes conservan los rangos; eliminar ceros o cambiar qué fuente participa sí puede cambiar el coeficiente.

El archivo local spearman.npz contiene el orden de las series y matrices simétricas rho, p, q, n, n_ishii y n_gerosa. Los conteos se refieren a pares válidos en la escala de trabajo, incluso si una columna es constante. Cada correlación recalcula los rangos en los cultivos donde ambos valores están presentes. Un coeficiente requiere al menos tres pares y variación en ambos miembros. El p bilateral usa la aproximación t con n−2 grados de libertad; q usa Benjamini–Hochberg sobre los pares únicos estimables, excluida la diagonal. Son indicadores exploratorios: con tres o cuatro pares, empates, cultivos WT relacionados o diferencias entre fuentes no constituyen evidencia confirmatoria. No se usa q para autorizar imputaciones. atributos.csv.gz conserva además magnitud, signo y procedencia para cada objetivo, incluso si su correlación es indefinida.

![Correlaciones y soporte](resultados/estudio/spearman.png)

## Regresión y transformación inversa (bloque 5)

La unidad de selección es la serie analítica. Se comparan dos políticas, una con al menos cuatro pares y sin mínimo de magnitud, otra con siete y |rho| ≥ 0,5. Son alternativas de sensibilidad evaluadas conjuntamente, no estimaciones de un umbral universal ni un diseño factorial que separe cada umbral. El límite de cuatro coincide con el mínimo para ajustar una pendiente con margen residual. El ranking pondera |rho| por la raíz del número de pares y por la fracción de atributos presentes cuando el objetivo no es utilizable en Ishii de entrenamiento (si no hay tales casos, usa la disponibilidad general). No inspecciona valores del grupo de prueba. Excluye la propia columna y etiquetas idénticas; la identidad química de señales ambiguas requiere revisión individual.

Las regresiones OLS simples prueban un metabolito, proteína o flujo. Las múltiples prueban dos del mismo tipo, un metabolito más una proteína o esos dos bloques más una variable adicional (otras variables, incluidos transcritos). «Met» incluye señales intra y extracelulares; los flujos también cuentan con su propia familia. Si dos atributos elegidos comparten |rho| ≥ 0,90, el ajuste tiene rango deficiente, número de condición >30 o menos de 2p+2 casos completos, se descarta. Son protecciones del diseño, no leyes biológicas. En regresión una covariable ausente en la consulta impide responder. Se compara también mediana en log, KNN3 e iterativo con Bayesian Ridge sobre hasta tres acompañantes metabólicos. Estos dos últimos controles tienen un filtro de donantes/solapamiento. No se añade otro regresor penalizado sin evidencia de necesidad.

En coeficientes.csv.gz, el primer coeficiente es el intercepto; los siguientes corresponden al orden de atributos. Se documentan tamaño de entrenamiento, R² de ajuste, condicionamiento, dispersión residual, asociación entre residuo absoluto y ajuste y, para el iterativo, avisos de convergencia. estabilidad.csv.gz informa frecuencia y signo de los atributos seleccionados entre bloques. El archivo de residuos externos y la figura local residuos.png permiten examinar generalización y heterocedasticidad (diagnóstico descriptivo, sin test automático).

Para un objetivo con media y escala de entrenamiento μ y s en log, la predicción central es exp(μ+s·z). Es centro geométrico y estima una mediana condicional si la mediana del error logarítmico es cero. Para aproximar la media aritmética se ensaya el factor medio exp(residuo_log) del propio entrenamiento. Depende de la estabilidad de los residuos entre condiciones; no corrige automáticamente heterocedasticidad. inversion.csv compara el sesgo externo de ambas opciones. La regla principal utiliza la predicción central.

## Validación y decisión (bloque 6)

- Prueba: 30 cultivos principales, cinco particiones externas por perturbación; tres internas agrupadas dentro de cada entrenamiento. Los cuatro WT de otras diluciones se reservan para descripción. A entrena con Ishii; B añade las ocho condiciones MMC2 solo al entrenamiento. Cada máscara simula un único metabolito intracelular positivo desconocido, con los demás faltantes naturales intactos. No se evaluaron ocultaciones simultáneas ni transferencia a otras tasas de dilución.
- Se reestiman escala, correlaciones, panel, parámetros y orden de métodos en cada entrenamiento. Las dos fuentes comparten columna solo cuando existe correspondencia documentada. El archivo de predicciones permite reconstruir cada máscara con el par cultivo–objetivo y el bloque.
- Para habilitar un método específico se requiere cobertura interna ≥70 % de la mediana, menor error absoluto en las mismas observaciones, ganancia media por grupo superior a un error estándar y mejora en al menos dos bloques internos. La mediana queda como control general. Los finalistas se ordenan por ganancia interna frente al control; distintas alternativas pueden tener diferente soporte. Se publican contrastes externos directos entre paneles para que una ganancia frente a mediana no se interprete como prueba del aporte proteico.
- Para el radio nominal del 90 %, se ordenan los máximos absolutos de error en cada grupo interno. Se toma el elemento ceil(0,9·(G+1)); si no existe (menos de nueve grupos) la regla se abstiene. En prueba solo devuelve una estimación con radio ≤2 IQR del objetivo en Ishii de entrenamiento. El intervalo es [max(0,pred−radio), pred+radio] en mM. Es calibración empírica con selección interna, no garantía conformal independiente. Se mide su cobertura externa **entre las predicciones emitidas**.
- Decisión para aplicar el catálogo: exigir por objetivo al menos nueve grupos externos con respuesta, respuesta en ≥50 % de las consultas positivas y cobertura empírica del intervalo ≥90 %. Se prefiere A; B solo se recomienda si cumple esos mínimos y supera A sobre al menos diez consultas comunes, con ventaja superior a un error estándar de grupos y en al menos tres bloques. Si ninguna opción satisface la regla, abstenerse. Son mínimos operativos conservadores: esta recomendación posterior a la validación requiere una cohorte nueva para evaluar su propia selección. Tampoco se extrapola a censura ni se autoriza una identidad incierta. No se escribe ningún valor en la matriz experimental.

```mermaid
flowchart TD
  A["Separar grupos y ocultar el objetivo"] --> B["Calcular rangos y soporte en entrenamiento"]
  B --> C["Comparar modelos en bloques internos"]
  C --> D{"¿Ganancia estable frente a mediana?"}
  D -->|Sí| E["Probar modelos habilitados"]
  D -->|No| F["Evaluar mediana general"]
  E --> G{"¿Atributos y radio admisibles?"}
  F --> G
  G -->|Sí| H["Evaluar error e intervalo fuera del grupo"]
  G -->|No| I["Abstención"]
  H --> J{"¿Supera los mínimos externos del objetivo?"}
  J -->|Sí| K["Elegir escenario para la aplicación"]
  J -->|No| I
```

global.csv resume micro (cada celda pesa igual) y macro (cada objetivo con predicción pesa igual). metricas.csv.gz separa cada metabolito y unidad; R² solo se interpreta con variación y observaciones suficientes. comparaciones.csv.gz usa las mismas celdas, incluyendo deltas por grupo y bloque. condiciones.csv localiza perturbaciones difíciles. La ausencia de predicción reduce cobertura y no equivale a error cero.


El catálogo local catalogo_final.csv.gz conserva las opciones en orden de aplicación: se recalculan los criterios con predicciones fuera de grupo y se reajustan los atributos con todos los cultivos permitidos por el escenario. Si no queda ninguna opción con soporte y radio admisible, la decisión definitiva pasa a abstención. La aplicación a huecos reales y su sensibilidad se describen en [resultados finales](resultados/final/README.md).
