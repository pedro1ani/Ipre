"""Una fila por cultivo Ishii con ensayo metabolómico o condición estacionaria MMC2."""
import sqlite3
from contextlib import closing
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

RAIZ = Path(__file__).resolve().parents[1]
BD = RAIZ / "data/concentraciones_mM.db"
AUX = RAIZ / "sources/ecoli_auditada_v3.db"


def conexion(ruta):
    return closing(sqlite3.connect(ruta.as_uri() + "?mode=ro", uri=True))


def datos():
    with conexion(BD) as db:
        met = pd.read_sql_query("""
            SELECT sample_key AS muestra, analyte_id AS variable, dataset_id AS fuente,
                   original_label AS etiqueta, compartment AS tipo, protocol AS protocolo,
                   unit_original AS unidad, value_original AS valor, value_mM AS comparable,
                   conversion_divisor AS divisor, absence_code AS estado, source_sheet AS hoja,
                   source_cell AS celda, measurement_uid AS registro, is_imputed
            FROM metabolite_measurements_mM WHERE dataset_id IN ('ISHII2007','MMC2')
            ORDER BY measurement_uid""", db)
    assert met.is_imputed.eq(0).all()
    np.testing.assert_allclose(met.valor / met.divisor, met.comparable, equal_nan=True)
    met["serie_modelo"] = met.variable
    h = pd.read_csv(RAIZ / "auditoria/homologacion_maestra.csv")
    pares = h.loc[h.fila_elegida_ishii.eq(True), ["analyte_id", "metabolito"]].copy()
    pares["gerosa"] = "MMC2:" + pares.metabolito
    assert pares.analyte_id.is_unique and pares.gerosa.is_unique
    assert set(pares.gerosa) <= set(met.variable)
    for par in pares.itertuples():
        met.loc[met.variable.isin([par.analyte_id, par.gerosa]), "serie_modelo"] = "comun:" + par.metabolito
    meta = pd.read_csv(RAIZ / "auditoria/metadatos.csv", index_col="sample_id")
    meta = meta.loc[sorted(met.muestra.unique())].copy()
    with conexion(AUX) as db:
        muestras = pd.read_sql_query("""
            SELECT sample_id, dry_cell_weight_g_per_L, protein_lcms_series_s2,
                   mrna_series_s2 FROM ishii_samples""", db, index_col="sample_id")
        meta = meta.join(muestras)
        meta["cohorte"] = np.where(meta.dataset_id.eq("MMC2"), "Gerosa_estacionaria",
                                   np.where(meta.incluida, "Ishii_principal", "Ishii_WT_otra_dilucion"))
        meta = meta.drop(columns=["incluida", "rol", "pendiente"])
        prot = pd.read_sql_query("""
            SELECT r.sample_id AS muestra, m.protein_id_original AS etiqueta,
                   r.protein_series_id AS serie, m.concentration_unit AS unidad,
                   m.concentration_original AS valor, m.value_status AS estado,
                   m.csv_conc_column || m.csv_row_original AS celda, m.run_id AS registro
            FROM ishii_protein_measurements m JOIN ishii_sample_runs r USING(run_id)""", db)
        prot["variable"] = "proteina:P" + prot.serie.astype(str) + ":" + prot.etiqueta
        prot = prot.assign(tipo="proteina", fuente="ISHII2007", hoja="proteins")
        tablas = [met, prot]
        for tabla, nombre, tipo in [
            ("flux_measurements", "flux_id_original", "flujo"),
            ("physiology_measurements", "variable_id", "fisiologia"),
        ]:
            t = pd.read_sql_query(f"""
                SELECT condition_id AS muestra, {nombre} AS etiqueta, unit AS unidad,
                       value AS valor, measurement_id AS registro, source_sheet AS hoja
                FROM {tabla} WHERE dataset_id='MMC2'""", db)
            t = t.assign(variable="MMC2:" + tipo + ":" + t.etiqueta, tipo=tipo,
                         fuente="MMC2", estado=np.where(t.valor.notna(), "reported", "sin_valor"))
            tablas.append(t)
    tablas.append(ensayos_excel(meta.index))
    t = pd.concat(tablas, ignore_index=True)
    t["serie_modelo"] = t.serie_modelo.fillna(t.variable)
    otras = t.divisor.isna()
    t.loc[otras, "comparable"] = t.loc[otras, "valor"]
    t.loc[otras, "divisor"] = 1.
    if t.duplicated(["muestra", "serie_modelo"]).any() or not t.muestra.isin(meta.index).all():
        raise ValueError("Serie ambigua o muestra no documentada")
    return t, meta, pares


def ensayos_excel(ids):
    """Ensayos Ishii no importados en SQL; solo columnas identificadas del panel."""
    libro = load_workbook(RAIZ / "sources/ishii.xlsx", read_only=True, data_only=True)
    registros = []
    bloques = [
        ("rates", [3, 4, 5, 7, 8, 9, 10, 11, 12], "tasa", "mmol/gDCW/h"),
        ("fluxes", range(3, 46), "flujo_relativo", "% captacion"),
        ("fluxes", range(47, 54), "intercambio", "adimensional"),
        ("final fluxes", range(3, 46), "flujo_absoluto", "mmol/gDCW/h"),
        ("mRNA", range(5, 93), "ARNm", "copias/µg ARN total"),
    ]
    for hoja, filas, tipo, unidad in bloques:
        a = list(libro[hoja].values)
        for j, muestra in enumerate(a[0]):
            if muestra not in ids or (tipo == "ARNm" and a[3][j] != "Conc"):
                continue
            serie = str(a[1][j]) if tipo == "ARNm" else ""
            for i in filas:
                etiqueta, bruto = a[i-1][0], a[i-1][j]
                if not etiqueta:
                    continue
                celda = get_column_letter(j+1) + str(i)
                valor = pd.to_numeric(str(bruto).split("±")[0], errors="coerce")
                if pd.isna(valor) and bruto is not None and str(bruto).strip().lower() not in {"-", "nan", ""}:
                    raise ValueError((hoja, celda, bruto))
                estado = "reported" if pd.notna(valor) else ("guion" if bruto == "-" else "sin_valor")
                registros.append(dict(muestra=muestra, variable=f"Ishii:{tipo}:{serie}:{i}",
                                      etiqueta=etiqueta, tipo=tipo, unidad=unidad, valor=valor,
                                      estado=estado, fuente="ISHII2007", hoja=hoja, celda=celda,
                                      serie=serie, registro=f"ishii.xlsx:{hoja}:{celda}"))
    libro.close()
    return pd.DataFrame(registros)


class Base:
    """Datos comunes de lectura. Ningún resultado de imputación entra en esta matriz."""

    def __init__(self):
        from .transformar import transformar

        self.traza, self.meta, self.pares = datos()
        self.maestro = pd.read_csv(RAIZ / "auditoria/homologacion_maestra.csv")
        self.fisica = self.traza.pivot(index="muestra", columns="serie_modelo",
                                       values="comparable").loc[self.meta.index]
        self.series = (self.traza.drop_duplicates("serie_modelo").set_index("serie_modelo")
                       .loc[self.fisica.columns, ["tipo", "etiqueta"]].copy())
        for c in ["dry_cell_weight_g_per_L", "dilution_rate_h_inv"]:
            self.fisica[c] = self.meta[c]
            self.series.loc[c] = ["experimental", c]
        self.x = transformar(self.fisica, self.series.tipo)
        self.principal = self.meta.index[self.meta.cohorte.eq("Ishii_principal")]
        self.gerosa = self.meta.index[self.meta.dataset_id.eq("MMC2")]
        self.series["familia"] = self.series.tipo.map(familia)
        unidades = self.traza.drop_duplicates("serie_modelo").set_index("serie_modelo").unidad
        self.series["unidad_comparable"] = unidades.reindex(self.series.index)
        self.series.loc[self.series.tipo.isin(["intracellular","extracellular"]), "unidad_comparable"] = "mM"
        self.series.loc[["dry_cell_weight_g_per_L", "dilution_rate_h_inv"], "unidad_comparable"] = ["g/L", "h⁻¹"]
        self.objetivos = self.series.index[self.series.tipo.eq("intracellular")]
        self.fichas = (self.traza.loc[self.traza.tipo.eq("intracellular"),
                                     ["serie_modelo", "variable", "fuente", "etiqueta", "protocolo"]]
                       .drop_duplicates().merge(self.maestro[["analyte_id", "nombre_homologado",
                                                             "id_quimico_externo", "id_modelo", "metabolito",
                                                             "contraparte_propuesta"]],
                                                left_on="variable", right_on="analyte_id", how="left",
                                                validate="many_to_one"))
        assert self.x.columns.is_unique and self.meta.index.is_unique

    def incompatibles(self, objetivo):
        # Una segunda lectura del mismo analito no debe revelar el valor ocultado.
        f = self.fichas
        obj = f[f.serie_modelo.eq(objetivo)]
        excluir = {objetivo}
        for campo in ["etiqueta", "nombre_homologado", "id_quimico_externo", "id_modelo"]:
            valores = obj[campo].dropna().astype(str).str.casefold()
            excluir.update(f.loc[f[campo].astype("string").str.casefold().isin(valores), "serie_modelo"])
        excluir.update(self.series.index[self.series.etiqueta.astype(str).str.casefold().isin(
            obj.etiqueta.str.casefold())])
        return excluir


def familia(tipo):
    if tipo in ("intracellular", "extracellular"):
        return "metabolitos"
    if tipo.startswith("flujo") or tipo == "intercambio":
        return "flujos"
    return {"proteina": "proteinas", "ARNm": "ARNm"}.get(tipo, "otras")


def buscar(base, consulta):
    import unicodedata

    def normalizar(texto):
        return "".join(c for c in unicodedata.normalize("NFKD", str(texto).casefold())
                       if not unicodedata.combining(c)).strip()

    f = base.fichas.copy()
    q = normalizar(consulta)
    if not q:
        raise ValueError("Indica un nombre o identificador de serie intracelular.")
    ids = f.serie_modelo.str.casefold().eq(q) | f.variable.str.casefold().eq(q)
    alias = {"fumarato": "fumarate", "succinato": "succinate",
             "fosfoenolpiruvato": "phosphoenolpyruvate", "malato": "malate",
             "citrato": "citrate", "adenina": "adenine", "piruvato": "pyruvate",
             "glucosa-6-fosfato": "g6p", "fructosa-6-fosfato": "f6p",
             "ribulosa-5-fosfato": "ru5p-d"}
    if not ids.any():
        termino = alias.get(q, q)
        campos = f[["serie_modelo", "variable", "etiqueta", "nombre_homologado",
                    "id_modelo", "id_quimico_externo", "contraparte_propuesta"]].fillna("").map(normalizar)
        ids = campos.eq(termino).any(axis=1)
        if not ids.any():
            ids = campos.apply(lambda s: s.str.contains(termino, regex=False)).any(axis=1)
        # Una contraparte propuesta sirve para mostrar opciones, nunca para unir columnas.
        claves = set(f.loc[ids, "contraparte_propuesta"].dropna()) | set(f.loc[ids, "metabolito"].dropna())
        ids |= f.contraparte_propuesta.isin(claves) | f.metabolito.isin(claves)
    return f[f.serie_modelo.isin(f.loc[ids, "serie_modelo"])][
        ["serie_modelo", "etiqueta", "protocolo", "fuente", "variable"]].drop_duplicates()


def resolver(base, consulta, preguntar=None):
    opciones = buscar(base, consulta)
    series = opciones.serie_modelo.unique()
    if len(series) != 1:
        mensaje = ("Ninguna serie coincide." if not len(series) else
                   "Hay varias series. Indica su identificador analítico:\n" +
                   opciones.to_string(index=False))
        if len(series) > 1 and preguntar is not None:
            elegido = preguntar(mensaje+"\nID de la serie: ").strip()
            if elegido in series:
                return elegido
        raise ValueError(mensaje)
    return series[0]


def identidad(base, objetivo):
    if objetivo.startswith("comun:"):
        return "homologada"
    f = base.maestro[base.maestro.analyte_id.eq(objetivo)]
    if f.empty or not objetivo.startswith("ISHII:"):
        return "identidad_fuente"
    r = f.iloc[0]
    if (r.composite or "+" in r.original_label or r.nombre_repetido_en_base
            or r.original_label.startswith(("Divalent ion", "?"))
            or r.original_label in {"Glycerophosphorate", "Keramine"}
            or r.source_row in {52, 132, 133, 524}):
        return "requiere_revision"
    return "nominal_Ishii"
