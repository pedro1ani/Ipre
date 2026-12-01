"""Construye los entregables: python -m ipre."""
import hashlib
import json
import platform
from importlib.metadata import version

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .matriz import AUX, BD, RAIZ, conexion, datos
from .transformar import EscalaLog, logaritmo, unidades_publicadas


def construir(destino):
    destino.mkdir(parents=True, exist_ok=True)
    t, meta, pares = datos()

    def matriz(columna, campo):
        return t.pivot(index="muestra", columns=columna, values=campo).reindex(meta.index)

    original = matriz("variable", "valor")
    valores = matriz("serie_modelo", "comparable")
    mascara = matriz("serie_modelo", "estado")
    # Un registro ausente no demuestra por sí solo que el laboratorio intentó medirlo.
    for fuente, ids in meta.groupby("dataset_id").groups.items():
        ajenas = valores.columns.difference(t.loc[t.fuente.eq(fuente), "serie_modelo"])
        mascara.loc[ids, ajenas] = "fuera_diseno_fuente"
    for tipo in ["proteina", "ARNm"]:
        for _, bloque in t[t.tipo.eq(tipo)].groupby("serie"):
            sin_corrida = meta.index[meta.dataset_id.eq("ISHII2007") & ~meta.index.isin(bloque.muestra)]
            mascara.loc[sin_corrida, bloque.serie_modelo.unique()] = "sin_corrida_de_serie"
    mascara = mascara.fillna("sin_registro_muestra_serie")
    dic = t[["variable", "serie_modelo", "fuente", "tipo", "etiqueta", "unidad",
             "divisor", "hoja", "protocolo"]].drop_duplicates().set_index("variable")
    assert dic.index.is_unique
    dic["unidad_comparable"] = dic.unidad.where(~dic.tipo.isin(["intracellular", "extracellular"]), "mM")
    dic["usar_log"] = dic.tipo.isin(["intracellular", "extracellular", "proteina", "ARNm"])
    nativa = unidades_publicadas(valores, dic, meta)
    np.testing.assert_allclose(nativa[original.columns], original, equal_nan=True)
    x = valores[dic.loc[dic.usar_log, "serie_modelo"].unique()].sort_index(axis=1)
    log = logaritmo(x)
    estado_log = mascara[x.columns].copy()
    estado_log[x.eq(0)] = "cero_observado_sin_log"
    estado_log[x.lt(0)] = "negativo_observado_sin_log"
    escala = EscalaLog().fit(x)
    z = escala.transform(x)
    recuperado = escala.inverse_transform(z)
    np.testing.assert_allclose(recuperado[escala.activas],
                               x[escala.activas].where(x[escala.activas] > 0), equal_nan=True)
    # Inventario de huecos dentro de un ensayo respaldado por medidas positivas en la fuente.
    candidatos = mascara.eq("not_detected_unspecified")
    for fuente, ids in meta.groupby("dataset_id").groups.items():
        candidatos.loc[ids] &= valores.loc[ids].gt(0).any()
    # Presencia de una celda no equivale a elegibilidad química o predictiva.
    for nombre, tabla in [
        ("matriz_original", original), ("matriz_comparable", valores), ("mascara", mascara),
        ("diccionario", dic), ("muestras", meta), ("candidatos_a_evaluar", candidatos),
        ("matriz_log", log), ("estado_log", estado_log), ("z_descriptiva", z),
        ("parametros_descriptivos", escala.parametros),
    ]:
        if nombre in {"muestras", "diccionario", "parametros_descriptivos"}:
            tabla.to_csv(destino / (nombre + ".csv"))
        else:
            tabla.to_csv(destino / (nombre + ".csv.gz"), compression={"method": "gzip", "mtime": 0})
    pares.to_csv(destino / "homologacion.csv", index=False)
    t.to_csv(destino / "trazabilidad.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    inventario_sql = []
    for ruta in [BD, AUX]:
        with conexion(ruta) as db:
            for (tabla,) in db.execute("select name from sqlite_master where type='table' and name not like 'sqlite_%' order by name"):
                n = db.execute(f'SELECT COUNT(*) FROM "{tabla}"').fetchone()[0]
                inventario_sql.append((ruta.name, tabla, n))
    pd.DataFrame(inventario_sql, columns=["base", "tabla", "filas"]).to_csv(
        destino / "tablas_sql.csv", index=False)
    resumen = []
    for fuente, ids in meta.groupby("dataset_id").groups.items():
        bloque = valores.loc[ids]
        sub = t[t.fuente.eq(fuente)]
        simultaneos = sub[sub.valor.notna()].groupby("muestra").tipo.agg(set)
        resumen.append(dict(fuente=fuente, muestras=len(ids), observados=bloque.count().sum(),
                            faltantes=bloque.isna().sum().sum(), fraccion_faltante=bloque.isna().mean().mean(),
                            fuera_diseno=mascara.loc[ids].eq("fuera_diseno_fuente").sum().sum(),
                            candidatos=candidatos.loc[ids].sum().sum(),
                            proteina_y_metabolito=sum({"proteina", "intracellular"} <= v for v in simultaneos)))
    pd.DataFrame(resumen).to_csv(destino / "resumen.csv", index=False)
    inventario = t.groupby(["fuente", "tipo"]).agg(series=("variable", "nunique"),
                                                    observados=("valor", "count"), registros=("valor", "size"))
    inventario.to_csv(destino / "series.csv")
    graficar(destino, valores, mascara, x, log, z)
    entradas = [BD, AUX, RAIZ / "sources/ishii.xlsx", RAIZ / "auditoria/homologacion_maestra.csv",
                RAIZ / "auditoria/metadatos.csv"]
    config = dict(python=platform.python_version(), paquetes={p: version(p) for p in
                  ["pandas", "numpy", "scikit-learn", "scipy", "matplotlib", "openpyxl"]},
                  sha256={str(p.relative_to(RAIZ)): hashlib.sha256(p.read_bytes()).hexdigest() for p in entradas})
    (destino / "ejecucion.json").write_text(json.dumps(config, indent=2) + "\n")
    return pd.DataFrame(resumen)


def graficar(destino, valores, mascara, x, log, z):
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    colores = ["#ececec", "#deac5d", "#17675d"]
    ids = sorted(valores.index, key=lambda s: (s.startswith("MMC2_"), s))
    estado = np.where(valores.loc[ids].notna(), 2,
                      np.where(mascara.loc[ids].eq("fuera_diseno_fuente"), 0, 1))
    fig, ax = plt.subplots(figsize=(11, 4))
    ax.imshow(estado, aspect="auto", interpolation="nearest", cmap=ListedColormap(colores))
    ax.set(xlabel="Series analíticas (orden del diccionario de la matriz comparable)",
           title="Disponibilidad por muestra y serie", yticks=[0, 33, 34, 41],
           yticklabels=[ids[i] for i in [0, 33, 34, 41]])
    ax.axhline(33.5, color="black", linewidth=.7)
    ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(colores, [
        "Fuera del diseño de la fuente", "Sin valor", "Observado"])], loc="upper center",
        bbox_to_anchor=(.5, -.18), ncol=3)
    fig.tight_layout()
    fig.savefig(destino / "disponibilidad.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(10, 5))
    for fila, col in enumerate(["comun:pep", "comun:succ"]):
        for ax, tabla, titulo in zip(axes[fila], [x, log, z], ["mM", "ln(C / 1 mM)", "z descriptivo"]):
            for fuente, conjunto in [("Ishii", ~x.index.str.startswith("MMC2_")),
                                     ("Gerosa", x.index.str.startswith("MMC2_"))]:
                ax.hist(tabla.loc[conjunto, col].dropna(), bins=9, histtype="step", label=fuente)
            ax.set(xlabel=titulo, ylabel=col.split(":")[1] + " · frecuencia")
    axes[0, 0].legend()
    fig.tight_layout()
    fig.savefig(destino / "transformaciones.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    print(construir(RAIZ / "resultados").to_string(index=False))
