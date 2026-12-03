# IPre · ¿Cómo imputar una serie intracelular de *E. coli*?

El usuario indica un metabolito o un identificador de serie. El protocolo pregunta **qué datos medidos permiten estimar sus concentraciones faltantes, con qué método y en qué cultivos hay evidencia para hacerlo**. Para responder, oculta concentraciones conocidas de Ishii, compara métodos sobre las mismas mediciones y evalúa en perturbaciones que no participaron en la selección. Solo después trata las no detecciones reales. Las concentraciones experimentales se conservan en mM.

**[Abrir el notebook principal](notebooks/analisis.ipynb)** · [Criterios de selección, intervalos y límites](METODO.md).

## Ejecutar un objetivo

Con Python 3.12, desde la raíz del repositorio:

```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m ipre "succinato"
```

En el notebook solo se cambia la celda `objetivo = "comun:fum"` y se ejecutan todas las celdas. En terminal, `python -m ipre --buscar malato` muestra opciones sin entrenar. Por ejemplo, malato de Ishii y L-malato de Gerosa tienen identificadores distintos: buscar por nombre no los homologa. En una terminal interactiva se pide el ID si el nombre es ambiguo. En ejecución desatendida, usa el ID exacto. No es necesario elegir la fuente, el método ni los hiperparámetros.

`python -m ipre preparar` exporta la infraestructura común en `resultados/preparacion/`; es opcional. El estudio individual lee las fuentes originales directamente. Para reproducir el notebook y las pruebas:

```bash
jupyter execute notebooks/analisis.ipynb --timeout=600
python -m unittest discover -s tests -v
```

## Experimento y unidad de análisis

Hay **42 filas**: 30 cultivos principales Ishii para validación y aplicación, cuatro WT a otras diluciones para descripción y ocho condiciones estacionarias MMC2 que pueden añadirse al entrenamiento. Ninguna condición de Gerosa se empareja artificialmente con un cultivo de Ishii. Las **1.750 series** más dos covariables conservan la distinción entre molécula, compartimento, ensayo y corrida. El buscador abarca **602 series intracelulares distintas**: 579 de Ishii y 43 de MMC2, con 20 compartidas. Una serie exclusiva de MMC2 se puede describir, pero no tiene verdades Ishii con las que validar este uso.

Las fuentes incluyen metabolitos intra y extracelulares, proteínas, ARNm, flujos, intercambios, tasas y condiciones. Los valores originales de Gerosa en µmol/g de peso seco se dividen por 2,3 mL/g para obtener mM. No se usan cocientes con glucosa. MMC3 y MMC4 se conservan para consulta documental; no aportan automáticamente cultivos ni predictores. [Inventario y homologación](auditoria/README.md).

## Cómo se toma la decisión

1. **Caracterizar.** El informe separa mediciones, no detecciones y ausencias por diseño. Muestra distribución, soporte por grupo y disponibilidad de cada familia en los cultivos donde falta el objetivo.
2. **Proponer predictores.** Se aplica ln a concentraciones y abundancias positivas. Flujos y tasas conservan su signo. Dentro de cada entrenamiento se ajusta `StandardScaler` y se vuelve a calcular el vector de Spearman del objetivo. Cuentan la magnitud de la asociación, sus pares medidos, la disponibilidad y la redundancia. El vector exploratorio de todas las filas no decide qué entra en un ajuste.
3. **Comparar.** Se prueban mediana, regresiones simples y múltiples, KNN e iterativo con Bayesian Ridge en paneles compatibles de metabolitos, proteínas, flujos, ARNm y otras variables. Para medir el aporte de Gerosa se compara también **el mismo panel y el mismo método**, retirando únicamente sus filas y reajustando la escala. Una configuración sin casos en común queda sin evaluar.
4. **Elegir y comprobar el margen.** Dentro de cada entrenamiento se comparan tres políticas: original, menor MAE y tolerancia del 5 %. La regla vigente busca más estimaciones específicas en huecos autorizados y cuenta por separado las medianas. Solo admite un deterioro de hasta el 5 % del MAE en las mismas mediciones internas que la referencia. Cinco pruebas por perturbación comprueban cuánto cambia realmente el error y cuántas predicciones aparecen o se pierden.
5. **Aplicar.** Se repite la selección interna con los 30 cultivos. Cada hueco autorizado recibe la primera opción validada que puede responder con información medida. Se distinguen estimación específica, mediana general y abstención. Las estimaciones no se convierten en predictores de otra celda.

## Objetivos de comprobación

Las pruebas reproducen el flujo para fumarato, PEP, succinato, AMP cíclico, 2-oxoglutarato y NADH, y comprueban qué sucede con una serie exclusiva de Gerosa y una sin mediciones útiles. Estos casos cubren distintas disponibilidades de datos, fuentes auxiliares y proteómica. No fijan de antemano el modelo que debe ganar.

En cada informe, «respuestas / mediciones ocultas» mide cobertura, no exactitud. La tabla distingue las celdas respondidas por ambas políticas de las que solo una pudo estimar. Un MAE ausente significa que no hubo errores evaluables. El margen del 5 % es una decisión metodológica interna: ni la desviación estándar ni los intervalos se multiplican por 1,05, y el error externo puede superar el margen.

Para saber si **el 5 % por sí mismo** ayudó, lee `efecto_tolerancia.csv`: fila `tolerancia_5` frente a `menor_mae`. `delta_reales` es la ganancia neta de huecos completados; `delta_especificas` muestra si solo se reemplazaron medianas; `delta_MAE_pct` compara las mismas verdades externas. El MAE de las respuestas adicionales aparece aparte. Comparar contra `original` incluye además el cambio en la exigencia de superar a la mediana. El informe final y la última celda del notebook explican los resultados para el metabolito seleccionado.

La [verificación de GitHub Actions](https://github.com/pedro1ani/Ipre/actions/workflows/verificar.yml) reconstruye también el código de control y contrasta las predicciones individuales antes de publicar el archivo agregado **comparacion-seis-objetivos**. Ese archivo contiene una fila por objetivo y política, sin datos por cultivo.

### Resultado en los seis metabolitos

En los 30 cultivos principales de Ishii había 62 concentraciones faltantes entre estas seis series. **Los tres protocolos completaron 11.** La diferencia está en qué información usaron: el original produjo tres estimaciones específicas y ocho medianas; tanto la regla de menor MAE (0 %) como la del 5 % produjeron once estimaciones específicas. Las ocho medianas que cambiaron correspondían a fumarato (7) y AMP cíclico (1).

| Objetivo | Ocultas con predicción: original / 0 % / 5 % | Total ocultas | Huecos reales al 5 %: específicas / medianas / pendientes | Cambio de MAE externo: 5 % vs. 0 % (n común) |
|---|---:|---:|---:|---:|
| Fumarato | 23 / 23 / 23 | 23 | 7 / 0 / 0 | -2,12 % (23) |
| Fosfoenolpiruvato (PEP) | 0 / 9 / 9 | 22 | 0 / 0 / 8 | 0 % (9) |
| Succinato | 15 / 21 / 21 | 27 | 3 / 0 / 0 | 0 % (21) |
| AMP cíclico | 23 / 29 / 29 | 29 | 1 / 0 / 0 | -6,77 % (29) |
| 2-oxoglutarato | 0 / 0 / 0 | 11 | 0 / 0 / 19 | No estimable (0) |
| NADH | 0 / 0 / 0 | 6 | 0 / 0 / 24 | No estimable (0) |

La regla del 5 % y la del 0 % respondieron a **las mismas 82 de 118 mediciones ocultas**. En esas mismas celdas el MAE bajó para fumarato y AMP cíclico y quedó igual para PEP y succinato. No hubo predicciones externas exclusivas del 5 % cuyo error pudiera medirse. El protocolo original respondió a 61 de 118: la diferencia hasta 82 ya se obtiene con la regla del 0 % y no puede atribuirse al margen. En PEP fue posible evaluar nueve predicciones externas, pero los ocho huecos reales siguieron pendientes. Para 2-oxoglutarato y NADH no hay un error estimable.

El intervalo nominal del 90 % contuvo 18 de las 21 mediciones de succinato para las que se emitió y 26 de 29 en AMP cíclico. Los intervalos se comprueban en mediciones conocidas: no se puede observar el error de las concentraciones realmente faltantes. [Ejecución que produjo estas cifras](https://github.com/pedro1ani/Ipre/actions/runs/46976422519) · [CSV agregado de los seis objetivos y tres protocolos](https://github.com/pedro1ani/Ipre/actions/runs/46976422519/artifacts/15656329055).

## Dónde mirar los resultados

Cada serie tiene una carpeta propia, por ejemplo `resultados/objetivos/comun__succ/`. Al ejecutar se generan las tablas detalladas, el informe y las figuras en tu copia. El notebook del repositorio se distribuye sin salidas incrustadas.

| Pregunta | Archivo dentro de la carpeta de la serie |
|---|---|
| ¿Qué se midió, dónde y con qué código de ausencia? | `caracterizacion.csv`, `disponibilidad.csv`, `disponibilidad_atributos.csv` |
| ¿Qué predictores tienen respaldo? | `spearman.csv`, `ajustes_y_predictores.csv.gz`, `estabilidad_coeficientes.csv` |
| ¿Aporta la fuente o la familia? | `evidencia_incremental.csv`, `comparacion_fuentes.csv`, `comparacion_atributos.csv` |
| ¿Cuánto se equivoca cada opción y cuánto responde? | `comparacion_modelos.csv`, `predicciones_configuraciones.csv.gz`, `validacion.csv`, `estabilidad_validacion.csv` |
| ¿Qué se ganó o sacrificó con el margen? | `comparacion_protocolos.csv`, `efecto_tolerancia.csv`, `validacion_protocolos.csv`, `aplicacion_protocolos.csv` |
| ¿Por qué se eligió o descartó una opción? | `restricciones.csv`, `seleccion_interna_final.csv`, `seleccion_por_bloque.csv`, `particiones.csv`, `metodologia_seleccionada.json` |
| ¿Cómo cambió la distribución? | `serie_final.csv`, `imputaciones.csv`, `abstenciones.csv`, `cambios_pre_post.csv`, `correlaciones_pre_post.csv`, `informe.md` y `figuras/` |

**Arquitectura.** `data/`, `sources/` y `auditoria/` contienen las fuentes y la curación. En `ipre/`, `matriz.py` integra y resuelve identidades; `transformar.py` controla las escalas; `asociaciones.py` construye el vector y los paneles; `regresiones.py` y `referencias.py` ajustan los métodos. `estudio.py` separa grupos y predice, `seleccion.py` elige y calibra la jerarquía, `completar.py` la aplica y `comparar_final.py` e `informe_estudio.py` describen sus efectos. La entrada `__main__.py` y el único notebook llaman al mismo procedimiento. Las pruebas en `tests/` regeneran los casos de aceptación desde las bases originales.

**Límite experimental.** La validación oculta positivos conocidos; una no detección podría depender de la concentración. Sin límite instrumental cuantificado ni una cohorte independiente, una predicción no se interpreta como medición ni un intervalo empírico como garantía. La similitud de las distribuciones antes y después de imputar tampoco demuestra exactitud.
