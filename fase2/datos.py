"""Cruza por cultivo (no por columna, serie o gen mutado) las mediciones originales."""
from contextlib import closing
from pathlib import Path
import sqlite3

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from openpyxl import load_workbook

from auditoria.verificar import verificar
from protocolo.datos import PRIV, RAIZ, leer_matriz, preparar

SALIDA = PRIV / "fase2"
SQL = RAIZ / "sources/ecoli_auditada_v3.db"
SQL_MM = RAIZ / "data/concentraciones_mM.db"
MIN_PARES = 10
MIN_GRUPOS = 5


def sql(archivo, consulta):
    with closing(sqlite3.connect(archivo.as_uri() + "?mode=ro", uri=True)) as db:
        return pd.read_sql_query(consulta, db)


def guardar(tabla, nombre, indice=False):
    opciones = {"compression": {"method": "gzip", "mtime": 0}} if nombre.endswith(".gz") else {}
    tabla.to_csv(SALIDA/nombre, index=indice, **opciones)


def figura_disponibilidad(prot, met):
    fig, ejes = plt.subplots(2, 1, figsize=(10, 6), constrained_layout=True, sharex=True)
    for ax, x, etiqueta in zip(ejes, [met, prot], ["135 metabolitos (mM)", "67 proteínas (mg/g de peso seco)"]):
        ax.imshow(x.notna().to_numpy().T, interpolation="nearest",
                  aspect="auto", cmap="Greys", vmin=0, vmax=1)
        ax.set_ylabel(etiqueta)
    ejes[-1].set_xticks(range(len(met)), met.index, rotation=90, fontsize=8)
    fig.suptitle("Ishii: cultivos alineados por identificador · negro = medido, blanco = ausente")
    fig.savefig(SALIDA/"disponibilidad.png", dpi=160)
    plt.close(fig)


def preparar_datos():
    SALIDA.mkdir(exist_ok=True, parents=True)
    verificar()
    preparar()  # coteja el origen Excel, las unidades y el inventario de señales de la fase I
    meta = leer_matriz("metadatos")
    anterior = leer_matriz("ishii")
    dic = pd.read_csv(RAIZ/"protocolo/resultados/inventario.csv")
    dic = dic[dic.variable.isin(anterior.columns)].set_index("variable").loc[anterior.columns]
    valores = sql(SQL_MM, """SELECT measurement_uid, analyte_id, sample_key, source_sheet, source_cell,
        value_original, value_mM, absence_code, unit_original, is_imputed FROM intracellular_mM
        WHERE dataset_id='ISHII2007'""")
    analitos = sql(SQL, """SELECT analyte_id, source_row FROM audit_analytes
        WHERE entity_type='metabolite' AND dataset_id='ISHII2007' AND compartment='intracellular'""")
    h = dic.reset_index().rename(columns={dic.index.name or "index": "variable"})
    h = h.merge(analitos, on="source_row", validate="one_to_one")
    valores = valores.merge(h[["variable", "analyte_id"]], on="analyte_id", validate="many_to_one")
    valores = valores[valores.sample_key.isin(anterior.index)]
    assert valores.measurement_uid.is_unique and valores.is_imputed.eq(
        0).all() and valores.unit_original.eq("mM").all()
    met = valores.pivot(index="sample_key", columns="variable", values="value_mM").reindex(
        index=anterior.index, columns=anterior.columns)
    pd.testing.assert_frame_equal(met, anterior, check_names=False, rtol=1e-13, atol=1e-14)
    guardar(valores, "metabolite_trace.csv.gz")
    medir = sql(SQL, """SELECT a.measurement_uid, a.original_label AS proteina, a.biological_group AS cultivo,
        a.sample_key AS corrida, r.protein_series_id AS serie, a.value_original AS abundancia,
        a.unit_original AS unidad, a.uncertainty_original AS cv_pct, a.absence_code AS estado,
        a.source_sheet AS hoja, a.source_cell AS celda, a.source_uncertainty_cell AS celda_cv, a.is_imputed
        FROM audit_measurements_readable a JOIN ishii_sample_runs r ON a.sample_key=r.run_id
        AND a.biological_group=r.sample_id WHERE a.entity_type='protein' AND a.dataset_id='ISHII2007'
        ORDER BY cultivo, corrida, proteina""")
    assert len(medir) == 2278 and not medir.duplicated(["corrida", "proteina"]).any()
    assert medir.is_imputed.eq(0).all() and medir.unidad.nunique(
    ) == 1 and medir.abundancia.dropna().ge(0).all()
    assert medir.abundancia.notna().equals(medir.estado.eq("reported"))
    guardar(medir, "protein_run_trace.csv.gz")
    m = medir[medir.cultivo.isin(met.index)].copy()
    prot = m.pivot_table(index="cultivo", columns="proteina", values="abundancia", aggfunc="median",
                         dropna=False).reindex(index=met.index, columns=sorted(medir.proteina.unique()))
    previa = leer_matriz("auxiliares").filter(like="prot:").rename(columns=lambda x: x[5:])
    pd.testing.assert_frame_equal(prot, previa.reindex_like(prot), check_names=False, rtol=1e-13, atol=1e-14)
    assert list(prot.index) == list(met.index)
    inventario = sql(SQL, "SELECT * FROM ishii_proteins").set_index("protein_id_original").reindex(prot.columns)
    inventario["unidad"] = medir.unidad.iloc[0]
    for nombre, datos in [("todas", medir), ("cohorte", m)]:
        g = datos.groupby("proteina")
        inventario["corridas_medidas_"+nombre] = g.abundancia.count()
        inventario["blancos_ensayo_" +
                   nombre] = g.estado.apply(lambda z: z.eq("not_detected_unspecified").sum())
        inventario["ceros_medidos_"+nombre] = g.abundancia.apply(lambda z: z.eq(0).sum())
        inventario["con_cv_"+nombre] = g.cv_pct.count()
    inventario["cultivos_medidos"] = prot.count()
    inventario["grupos_medidos"] = prot.notna().groupby(meta.loc[prot.index, "grupo"]).any().sum()
    inventario["valores_distintos"] = prot.nunique()
    inventario["utilizable_individualmente"] = ((prot.count() >= MIN_PARES) & (
        inventario.grupos_medidos >= MIN_GRUPOS) & (prot.nunique() >= 2))
    guardar(inventario.rename_axis("proteina"), "protein_inventory.csv", True)

    mapa = meta.copy()
    mapa["rol_fase_II"] = np.select([mapa.index.isin(met.index), mapa.dataset_id.eq("ISHII2007")],
                                    ["cohorte_primaria", "WT_dilucion_fuera_de_cohorte"], default="Gerosa_sin_proteoma_compatible")
    mapa["corridas_proteicas_SQL"] = mapa.index.map(
        medir.groupby("cultivo").corrida.nunique()).fillna(0).astype(int)
    mapa["proteinas_medidas"] = mapa.index.map(medir[medir.abundancia.notna()].groupby(
        "cultivo").proteina.nunique()).fillna(0).astype(int)
    trazas = leer_matriz("original_34_todas").reindex(columns=met.columns)
    mapa["metabolitos_panel_medidos"] = mapa.index.map(trazas.count(axis=1))
    mapa["metabolitos_homologados_MMC2_medidos"] = mapa.index.map(leer_matriz("mmc2").count(axis=1))
    mapa["corridas"] = mapa.index.map(medir.groupby(
        "cultivo").corrida.agg(lambda v: "|".join(sorted(set(v)))))
    mapa["correspondencia"] = np.select([mapa.dataset_id.eq("MMC2"), mapa.index == "KO05x", mapa.corridas_proteicas_SQL.eq(0)],
                                        ["sin_cultivo_emparejable_entre_estudios",
                                            "cabecera_proteomica_sin_datos", "sin_columna_proteomica"],
                                        default="mismo_identificador_de_cultivo; no_implica_misma_alicuota_o_minuto")
    guardar(mapa.rename_axis("cultivo_id"), "multiomics_sample_mapping.csv", True)
    guardar(pd.concat([met.add_prefix("met:"), prot.add_prefix("prot:")],
            axis=1).rename_axis("cultivo"), "multiomics_matrix.csv", True)

    filas = []
    for y in met:
        obs = met[y].notna()
        for gene in prot:
            p = prot[gene].notna()
            ambos = obs & p
            grupos = meta.loc[ambos.index[ambos], "grupo"].nunique()
            n, distinct_x, distinct_y = ambos.sum(
            ), prot.loc[ambos, gene].nunique(), met.loc[ambos, y].nunique()
            razon = ("menos_de_10_pares" if n < MIN_PARES else "menos_de_5_grupos" if grupos < MIN_GRUPOS
                     else "proteina_constante" if distinct_x < 2 else "objetivo_constante" if distinct_y < 2 else "elegible")
            filas.append(dict(objetivo=y, proteina=gene, observados_y=int(obs.sum()), huecos_y=int((~obs).sum()),
                              proteina_medida=int(p.sum()), ambos_medidos=int(n), grupos_con_pares=grupos, solo_metabolito=int((obs & ~p).sum()),
                              proteina_en_huecos=int((~obs & p).sum()), ninguno=int((~obs & ~p).sum()),
                              elegible_ajuste=razon == "elegible", motivo=razon))
    guardar(pd.DataFrame(filas), "multiomics_missingness.csv")
    libro = load_workbook(RAIZ/"sources/mmc2.xlsx", read_only=True, data_only=True)
    leyenda = libro["Estimation of enzyme abundances"]["B22"].value
    libro.close()
    assert "estimated" in leyenda.lower() and "transcript" in leyenda.lower()
    gfp = sql(SQL, "SELECT count(value) AS n, unit FROM mmc3_gfp_reporter_measurements GROUP BY unit")
    fuentes = pd.DataFrame([
        ("Ishii", "proteins!Conc", medir.unidad.iloc[0], int(
            medir.abundancia.count()), "medida absoluta; mediana de corridas del mismo cultivo"),
        ("Gerosa MMC2", "Estimation of enzyme abundances!B22", "log fold change", np.nan,
         "estimación desde transcritos; no hay tabla de concentraciones proteicas absolutas"),
        ("Gerosa MMC3", "GFP abundances from reporters", gfp.unit.iloc[0], gfp.n.sum(
        ), "reporteros dinámicos, no concentración proteica absoluta"),
        ("Gerosa MMC4", "reactions / metabolites", "anotación", np.nan, "modelo estequiométrico, no medición")
    ], columns=["fuente", "hoja", "unidad", "n_medidas_origen", "uso"])
    guardar(fuentes, "comparabilidad_estudios.csv")
    fig = meta.loc[met.index].copy()
    fig["q_C"] = pd.read_csv(PRIV/"fisiologia/condiciones.csv", index_col=0).q_C.reindex(met.index)
    figura_disponibilidad(prot, met)
    return met, prot, fig, h
