"""Relaciones en iML1515. Cada enlace conserva sus reacciones y su identidad química."""
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import re
from urllib.request import urlopen

import pandas as pd

from protocolo.datos import RAIZ
from .datos import SALIDA, SQL, guardar, sql

REVISION = "fea539283a3d4bfac5c115f7de93261ae614ef8b"
URL = f"https://raw.githubusercontent.com/SysBioChalmers/Ecoli-GEM/{REVISION}/model/iML1515.json"
SHA256 = "b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5"
MONEDAS = set("h h2o atp adp amp pi ppi coa nad nadh nadp nadph co2 o2 nh4 hco3 q8 q8h2 fad fadh2".split())


def cargar_modelo(ruta=None):
    if ruta is None:
        ruta = SALIDA.parent / "iML1515.json"
        if not ruta.exists():
            with urlopen(URL, timeout=45) as r:
                datos = r.read()
            if hashlib.sha256(datos).hexdigest() != SHA256:
                raise ValueError("La descarga no corresponde al modelo fijado.")
            ruta.write_bytes(datos)
    datos = Path(ruta).read_bytes()
    if hashlib.sha256(datos).hexdigest() != SHA256:
        raise ValueError("El modelo no corresponde a la versión de iML1515 documentada.")
    return json.loads(datos)


def unir(valores):
    return "|".join(sorted(set(str(v) for v in valores if pd.notna(v) and str(v))))


def mapear(prot, h, ruta=None):
    modelo = cargar_modelo(ruta)
    cur = sql(SQL, "SELECT * FROM ishii_mmc4_mapping")
    genes = modelo["genes"]
    rx = {r["id"]: r for r in modelo["reactions"]}
    por_gen, por_met, internas = defaultdict(set), defaultdict(set), defaultdict(set)
    for k, r in rx.items():
        for g in set(re.findall(r"\bb\d{4}\b", r["gene_reaction_rule"])):
            por_gen[g].add(k)
        for m in r["metabolites"]:
            if m.endswith("_c"):
                por_met[m].add(k)
        if r["gene_reaction_rule"] and all(m.endswith("_c") for m in r["metabolites"]):
            for m in r["metabolites"]:
                internas[m].add(k)
    filas = []
    for p in prot:
        z = cur[cur.protein_id_original.eq(p)]
        exactos = [g for g in genes if g["name"].casefold() == p.casefold()]
        alias = [g for g in genes if p.casefold() in {s.casefold()
                                                      for s in g["annotation"].get("refseq_synonym", [])}]
        candidatos = exactos or alias
        g = candidatos[0] if len(candidatos) == 1 and "identity_unresolved" not in set(z.final_status) else {}
        gid = g.get("id", "")
        ann = g.get("annotation", {})
        filas.append(dict(proteina=p, gen_modelo=g.get("name"), locus_K12=gid,
                          evidencia_gen=(
                              "simbolo_exacto" if exactos else "sinonimo_RefSeq_unico") if gid else "no_resuelta",
                          uniprot=unir(ann.get("uniprot", [])), ecogene=unir(ann.get("ecogene", [])),
                          ec_de_reacciones=unir(i for k in por_gen[gid]
                                                for i in rx[k]["annotation"].get("ec-code", [])),
                          reacciones_modelo=unir(por_gen[gid]), estatus_MMC4=unir(z.final_status),
                          reacciones_MMC4_funcionales=unir(z[z.final_status.str.startswith(
                              "functional_supported")].functional_annotation_reaction_id),
                          relacion_MMC4=unir(z.relationship_type), evidencia_cepa=unir(z.gene_identity_validation)))
    mapa_gen = pd.DataFrame(filas)
    guardar(mapa_gen, "protein_gene_mapping.csv")
    ms = {m["id"]: m for m in modelo["metabolites"] if m.get("compartment") == "c"}
    hom = pd.read_csv(RAIZ/"auditoria/homologacion_maestra.csv").set_index("analyte_id")
    quim = []
    for f in h.itertuples():
        o = hom.loc[f.analyte_id]
        quimico, via = "", "sin_identidad_univoca"
        if bool(o.fila_elegida_ishii) and pd.notna(o.id_modelo):
            candidato = str(o.id_modelo).replace("[c]", "_c").replace("-", "__")
            if candidato in ms:
                quimico, via = candidato, "homologacion_auditada"
        if not quimico and bool(o.fila_elegida_ishii) and pd.notna(o.id_quimico_externo):
            cs = [k for k, v in ms.items() if o.id_quimico_externo in v["annotation"].get("kegg.compound", [])]
            if len(cs) == 1:
                quimico, via = cs[0], "KEGG_unico_citosol"
        if not quimico and not o.composite:
            # No quitar prefijos de estereoquímica, asignar isómeros ni descomponer señales mixtas.
            nom = str(f.original_label).strip().casefold()
            cs = [k for k, v in ms.items() if nom in (v["name"].strip().casefold(), k[:-2].casefold())]
            if len(cs) == 1:
                quimico, via = cs[0], "nombre_o_abreviatura_BiGG_exacta"
        quim.append(dict(objetivo=f.variable, analito=f.analyte_id, etiqueta=f.original_label,
                         bigg_c=quimico, evidencia_quimica=via,
                         kegg=unir(ms.get(quimico, {}).get("annotation", {}).get("kegg.compound", []))))
    quim = pd.DataFrame(quim)
    guardar(quim, "identidad_metabolitos_red.csv")
    filas = []
    for g in mapa_gen.itertuples():
        propias = por_gen[g.locus_K12]
        vecinos = {}
        for k in sorted(propias):
            if not all(m.endswith("_c") for m in rx[k]["metabolites"]):
                continue
            for puente in sorted(rx[k]["metabolites"]):
                if puente[:-2] in MONEDAS or len(por_met[puente]) > 20:
                    continue
                for otra in sorted(internas[puente]-propias):
                    for m in rx[otra]["metabolites"]:
                        if m != puente:
                            vecinos.setdefault(m, (k, puente, otra))
        for y in quim.itertuples():
            directas = propias & por_met[y.bigg_c]
            puente = otra = primera = ""
            if not (y.bigg_c and g.locus_K12):
                clase = "identidad_no_resuelta"
            elif directas:
                clase, primera = "directa", sorted(directas)[0]
            elif y.bigg_c in vecinos:
                clase = "cercana_1_reaccion"
                primera, puente, otra = vecinos[y.bigg_c]
            else:
                clase = "sin_enlace_documentado"
            filas.append(dict(objetivo=y.objetivo, proteina=g.proteina, clase_biologica=clase,
                              gen=g.locus_K12, metabolito_BiGG=y.bigg_c, reaccion_proteina=primera,
                              regla_genica=rx[primera]["gene_reaction_rule"] if primera else "",
                              reacciones_directas=unir(directas), intermediario=puente, reaccion_objetivo=otra,
                              objetivo_moneda=y.bigg_c[:-2] in MONEDAS, fuente="BiGG iML1515"))
    tabla = pd.DataFrame(filas)
    guardar(tabla, "biological_protein_metabolite_mapping.csv")
    return tabla
