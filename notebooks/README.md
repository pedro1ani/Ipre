# Qué cuaderno abrir

Para una revisión corta, abra el [08 · Decisión final](08_validation.ipynb) y después el [07 · Qué datos ayudan a estimar un metabolito](07_imputation.ipynb). La [guía del protocolo](../docs/protocolo_imputacion.md) reúne el fundamento, los resultados y los comandos.

| Bloque | Cuaderno | Pregunta que responde |
| --- | --- | --- |
| 1 | [Auditoría](01_auditoria.ipynb) | ¿Cuáles son las unidades experimentales, las fuentes y las mediciones? |
| 2 | [Spearman](02_spearman.ipynb) | ¿Qué metabolitos varían juntos y cuántas observaciones respaldan la asociación? |
| 3 | [Selección estadística](03_feature_selection.ipynb) | ¿Mejora la predicción al seleccionar atributos dentro del entrenamiento? |
| 4 | [Integración multiómica](04_multiomics.ipynb) | ¿Qué proteínas y metabolitos se midieron en el mismo cultivo? |
| 5 | [Regresiones](05_regressions.ipynb) | ¿Cuándo una asociación con una proteína tiene también respaldo predictivo o bioquímico? |
| 6 | [Factibilidad](06_feasibility.ipynb) | ¿Los valores de las proteínas en los huecos reales se parecen a los de entrenamiento? |
| 7 | [Imputación multiómica](07_imputation.ipynb) | ¿Cómo elegir tres predictores, cuándo reducir el panel y qué aportan las proteínas sobre los mismos cultivos? |
| 8 | [Validación final](08_validation.ipynb) | ¿Cuántos valores se estimaron y qué errores, intervalos y abstenciones hubo? |

Selección de directorios: desde el repositorio se usa `salida_protocolo/fase1`, `fase2` o `aporte_datos` dentro de la misma carpeta base. `IPRE_DETALLE` cambia esa base. También se puede indicar el directorio de una fase individual con `IPRE_RESULTADOS_F1`, `IPRE_RESULTADOS_F2` o `IPRE_RESULTADOS_F3`. Para generar los resultados se usan los módulos `python -m fase1`, `python -m fase2` y `python -m fase3 todo`; si ya se dispone de las tablas basta con abrir el cuaderno y ejecutar sus celdas en orden.

Los cuadernos 07 y 08 también funcionan con los resúmenes de `docs/resultados/` de GitHub. Para seguir un cultivo individual use las tablas del estudio o el ZIP descomprimido.
