"""Salidas que permiten distinguir capacidad predictiva, cobertura y utilidad de la información externa."""
import hashlib
from pathlib import Path
import zipfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from protocolo.datos import RAIZ
from .diseno import BASE, CONFIGS, KNN_BASE, SALIDA, guardar
from .metricas import FINAL


def resumir_reglas(reglas):
    validas = reglas[reglas.habilitada & reglas.orden.gt(0)].copy()
    k = ["fold", "objetivo", "perfil"]
    g = reglas[reglas.clave.eq(BASE)][k].merge(
        validas[k].drop_duplicates(), on=k, how="left", indicator=True)
    sin = g[g["_merge"].eq("left_only")][k].assign(
        clave="ninguno", habilitada=False, orden=0, motivo="sin_metodo_validado")
    guardar(pd.concat([validas, sin], ignore_index=True), "final_imputation_rules.csv")


def atributos(splits):
    t = pd.concat([pd.read_csv(SALIDA/"particiones"/k/"atributos.csv.gz", keep_default_na=False).assign(fold=k)
                   for k in splits], ignore_index=True)
    guardar(t, "atributos_por_entrenamiento.csv.gz")
    t = t[~t.fold.str.contains("_")].copy()
    t["diseno"] = t.fold.str[0]
    t["atributo"] = (t.metabolitos+"|"+t.proteinas).str.strip("|").str.split("|", regex=False)
    a = t.explode("atributo").query("atributo!=''")
    g = a.groupby(["diseno", "config", "objetivo", "atributo"])
    frec = g.fold.nunique().reset_index(name="n_de_5_entrenamientos")
    frec["frecuencia"] = frec.n_de_5_entrenamientos/5
    guardar(frec, "feature_selection_stability.csv.gz")


def nuevos_objetivos(t):
    cols = ["prueba", "fold", "evento", "cultivo", "objetivo"]
    v = t[t.clave.isin([KNN_BASE, "M2/KNN3", "M3/Bayes", "M4/KNN3", "M5/KNN3", "M6/KNN3", FINAL])]
    x = v.pivot(index=cols, columns="clave", values="pred")
    filas = []
    for (prueba, y), z in x.groupby(level=["prueba", "objetivo"]):
        bb = z[KNN_BASE].notna()
        for c in z:
            a = z[c].notna()
            filas.append((prueba, y, c, int(bb.sum()), int(a.sum()), int((a & ~bb).sum()),
                          a.any() and not bb.any(), len(z)))
    guardar(pd.DataFrame(filas, columns=["prueba", "objetivo", "clave", "respuestas_KNN_base", "respuestas",
                                         "eventos_adicionales", "objetivo_sin_respuesta_base_con_respuesta_nueva", "eventos"]),
            "nuevos_objetivos.csv")
    partes = []
    for (prueba, y), z in t[t.clave.isin(["M1/Bayes", "M5/Bayes"])].groupby(["prueba", "objetivo"]):
        a = z[z.clave.eq("M1/Bayes")].set_index(["fold", "evento"])
        b = z[z.clave.eq("M5/Bayes")].set_index(["fold", "evento"]).loc[a.index]
        mask = a.sd.notna() & b.sd.notna()
        if not mask.any():
            continue
        for k, v in [("M1/Bayes", a[mask]), ("M5/Bayes", b[mask])]:
            ambas = a.lo90.notna() & b.lo90.notna() & mask
            w = v.loc[v.index.intersection(a.index[ambas])]
            partes.append((prueba, y, k, len(v), v.sd.mean(), (v.hi90_bayes-v.lo90_bayes).mean(),
                           v.verdad.between(v.lo90_bayes, v.hi90_bayes).mean(), len(
                               w), (w.hi90-w.lo90).mean(),
                           w.verdad.between(w.lo90, w.hi90).mean()))
    guardar(pd.DataFrame(partes, columns=["prueba", "objetivo", "clave", "eventos_bayes_comunes", "sd_media_mM",
            "amplitud90_bayes_mM", "cobertura90_bayes", "eventos_calibrados_comunes", "amplitud90_emp_mM",
                                          "cobertura90_emp"]), "incertidumbre_bayes_pareada.csv")
    stats = (t.groupby(["prueba", "clave", "motivo"], dropna=False).size().rename("eventos").reset_index())
    guardar(stats, "motivos_validacion.csv")
    figdata = t.drop_duplicates(["fold", "evento"]).groupby(["prueba", "tipo"]).agg(
        eventos=("evento", "size"), cultivos=("cultivo", "nunique"), grupos=("grupo", "nunique")).reset_index()
    guardar(figdata, "disponibilidad_mascaras.csv")


def resumen_lectura(real, metricas, pares):
    """Guardar tablas pequeñas que se pueden abrir en GitHub sin datos por cultivo."""
    from .metricas import CONTROL
    from .diseno import MODELOS

    referencias = [FINAL, CONTROL, BASE, KNN_BASE]
    cols = ["prueba", "clave", "eventos", "predicciones", "intervalos90", "grupos_con_pred", "MAE_mM",
            "RMSE_mM", "sesgo_mM", "cobertura_eventos", "cobertura_empirica90", "amplitud90_mM"]
    guardar(metricas.loc[metricas.clave.isin(referencias), cols], "resumen/validacion.csv")
    comp = pares.contraste.isin(["regla_vs_KNN", "regla_vs_mediana"])
    guardar(pares[comp], "resumen/validacion_pareada.csv")
    cambios = pd.read_csv(SALIDA/"cambios_frente_control.csv")
    conteo = cambios.groupby(["estado_control", "estado"]).size().rename("casillas").reset_index()
    assert conteo.casillas.sum() == len(real)
    guardar(conteo, "resumen/huecos.csv")
    tabla = pd.read_csv(SALIDA/"aporte_por_objetivo.csv", low_memory=False)
    cols = ["prueba", "objetivo", "contraste", "metodo", "casillas_comun", "casillas_solo_alt",
            "casillas_solo_ref", "grupos_comunes", "delta_MAE_grupos_mM", "IC95_inf_mM", "IC95_sup_mM",
            "q_BH", "precision", "alcance"]
    piloto = tabla.objetivo.isin(["pep", "succ"]) & tabla.perfil.eq("todos") & tabla.metodo.isin(MODELOS)
    guardar(tabla.loc[piloto, cols], "resumen/pilotos.csv")
    azar = pd.read_csv(SALIDA/"control_tamano_global.csv")
    guardar(azar, "resumen/tres_predictores.csv")
    fila = azar[azar.controles_exigidos.eq(32)].iloc[0]
    fig, ax = plt.subplots(figsize=(7.0, 3.4), layout="constrained")
    for i, d in enumerate(("E", "S")):
        a, b = fila["MAE_Spearman_"+d], fila["MAE_control_"+d]
        ax.plot([a, b], [i, i], color="#a6afba", lw=3, zorder=0)
        for valor, color, titulo in [(a, "#087274", "Tres por Spearman"), (b, "#a35229", "Tres al azar")]:
            ax.scatter(valor, i, s=80, color=color, label=titulo if i == 0 else None)
            ax.annotate(f"{valor:.3f}", (valor, i), xytext=(0, 9), textcoords="offset points", ha="center")
    ax.set(yticks=[0, 1], yticklabels=["Perturbaciones", "Series"], ylim=(-.45, 1.5), xlim=(0, .35),
           xlabel="Error absoluto medio por perturbación (mM)")
    ax.set_title(f"KNN con tres predictores · {int(fila.n):,} mediciones comunes".replace(",", "."))
    ax.legend(loc="lower left", ncol=2, fontsize=8, frameon=False)
    fig.savefig(SALIDA/"seleccion_tres.png", dpi=155)
    plt.close(fig)


def figuras(real):
    s = pd.read_csv(SALIDA/"final_model_comparison.csv")
    pares = pd.read_csv(SALIDA/"ablation_paired.csv")
    resumen_lectura(real, s, pares)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    metodos = ["KNN3", "Bayes", "Iterativo"]
    colores = ["#06696b", "#a64924", "#465799"]
    for ax, prueba in zip(axes, ["perturbacion", "serie"]):
        for i, (nombre, col) in enumerate(zip(metodos, colores)):
            f = pares[(pares.prueba.eq(prueba)) & (pares.contraste.eq("agregar_prot_seleccion")) &
                      (pares.modelo.eq("M5/"+nombre))].iloc[0]
            ax.plot([f.IC95_grupos_inf, f.IC95_grupos_sup], [i, i], lw=3, color=col)
            ax.scatter(f.delta_grupos_mM, i, color=col, zorder=3)
        ax.axvline(0, color="#666", ls="--", lw=1)
        ax.set(title=prueba.capitalize(), xlabel="Cambio de MAE por grupo (mM)",
               yticks=range(3), yticklabels=metodos)
        ax.invert_yaxis()
    fig.suptitle("Añadir proteínas a los mismos metabolitos · negativo = menor error")
    fig.savefig(SALIDA/"aporte_proteinas.png", dpi=155)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(8.3, 4), layout="constrained")
    v = s[s.clave.eq(FINAL)].set_index("prueba").loc[["perturbacion", "patrones", "serie"]]
    x = np.arange(3)
    ax.bar(x-.18, v.cobertura_eventos*100, .36, label="Intentos que recibieron predicción", color="#087274")
    ax.bar(x+.18, v.cobertura_empirica90*100, .36,
           label="Aciertos entre los intervalos emitidos¹", color="#d98b4e")
    ax.axhline(90, ls="--", lw=1, color="#444", label="Nivel nominal del intervalo: 90 %")
    ax.set(ylabel="Porcentaje", ylim=(0, 105), xticks=x, xticklabels=[
           "Perturbaciones", "Patrones de faltantes", "Series"])
    ax.legend(fontsize=8, loc="lower right")
    fig.suptitle("Regla de imputación: disponibilidad y calibración tienen denominadores distintos")
    fig.text(.01, 0, "¹ En los patrones repetidos, una medición tiene un voto.", fontsize=8)
    fig.savefig(SALIDA/"validacion_regla.png", dpi=155)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.5, 3), layout="constrained")
    v = real.estado.value_counts().reindex(
        ["estimacion_con_soporte", "sustitucion_general", "abstencion"], fill_value=0)
    barras = ax.barh(["Información del cultivo", "Mediana del entrenamiento",
                     "Pendiente"], v, color=["#077173", "#cf9a47", "#9b9d9d"])
    ax.bar_label(barras, padding=3)
    ax.set(xlim=(0, max(v)*1.15), xlabel="Casillas reales de Ishii",
           title=f"Destino de {len(real)} casillas sin medición")
    ax.invert_yaxis()
    fig.savefig(SALIDA/"huecos_reales.png", dpi=155)
    plt.close(fig)


ARCHIVOS = """configuracion_congelada.json protocolo_imputacion.md final_model_comparison.csv
final_metabolite_metrics.csv final_imputation_rules.csv final_model_rules_internas.csv.gz final_imputations.csv
final_abstentions.csv final_uncertainty.csv matriz_final_mM.csv matriz_observada_mM.csv estadisticos_antes_despues.csv external_predictions.csv.gz
ablation_paired.csv ablation_by_metabolite.csv motivos_validacion.csv nuevos_objetivos.csv incertidumbre_bayes_pareada.csv
feature_selection_stability.csv.gz atributos_por_entrenamiento.csv.gz reproduccion_control.csv balance_KNN.csv
sensibilidad_proteinas_ocultas.csv.gz gerosa_entrenamiento_separado.csv disponibilidad_mascaras.csv
aporte_proteinas.png validacion_regla.png huecos_reales.png seleccion_tres.png aporte_por_objetivo.csv reglas_aporte_internas.csv.gz
control_tamano_eventos.csv.gz control_tamano_global.csv control_tamano_metabolito.csv control_proteinas_mismos_cultivos.csv.gz
decisiones_control_665e4ac.csv cambios_frente_control.csv trazabilidad_piloto.csv control_665e4ac.json""".split()


def empaquetar():
    (SALIDA/"protocolo_imputacion.md").write_bytes((RAIZ/"docs/protocolo_imputacion.md").read_bytes())
    (SALIDA/"control_665e4ac.json").write_bytes((RAIZ/"docs/control_665e4ac.json").read_bytes())
    archivos = [SALIDA/n for n in ARCHIVOS]
    for tabla in sorted((SALIDA/"resumen").glob("*.csv")):
        copia = SALIDA/"docs"/"resultados"/tabla.name
        copia.parent.mkdir(parents=True, exist_ok=True)
        copia.write_bytes(tabla.read_bytes())
        archivos.extend([tabla, copia])
    for folder in ("particiones", "aplicacion"):
        archivos.extend(sorted((SALIDA/folder).glob("*/consultas.csv.gz")))
        archivos.extend(sorted((SALIDA/folder).glob("*/dominio.csv.gz")))
        archivos.extend(sorted((SALIDA/folder).glob("*/pred.npz")))
        archivos.extend(sorted((SALIDA/folder).glob("*/atributos.csv.gz")))
    for ip in sorted((RAIZ/"notebooks").glob("0[1-8]_*.ipynb")):
        # Una ejecución privada puede guardar cuadernos con resultados por cultivo en notebooks_ejecutados.
        copia = SALIDA/"notebooks"/ip.name
        copia.parent.mkdir(exist_ok=True)
        copia.write_bytes(ip.read_bytes())
        archivos.append(copia)
    archivos.extend(sorted((SALIDA/"notebooks_ejecutados").glob("0[1-8]_*.ipynb")))
    # Mantener los enlaces relativos de los cuadernos también en el ZIP.
    for nombre in ("aporte_proteinas.png", "validacion_regla.png", "seleccion_tres.png", "protocolo_imputacion.md"):
        copia = SALIDA/"docs"/nombre
        copia.parent.mkdir(exist_ok=True)
        copia.write_bytes((SALIDA/nombre).read_bytes())
        archivos.append(copia)
    marca = SALIDA/"SHA256SUMS.txt"
    marca.write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(SALIDA).as_posix()}\n"
                             for p in archivos), encoding="utf-8")
    salida = SALIDA.parent/"IPre_aporte_datos_resultados.zip"
    with zipfile.ZipFile(salida, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in [*archivos, marca]:
            z.write(p, p.relative_to(SALIDA))
    return salida
