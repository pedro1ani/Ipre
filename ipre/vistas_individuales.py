"""Lectura pedagógica del estudio individual. El ajuste se delega al protocolo existente."""

import json
from textwrap import shorten

from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from .__main__ import RESULTADOS, estudiar
from .completar import disponibilidad
from .estudio import MEDIANA as CONTROL, particiones
from .matriz import Base, identidad, resolver
from .seleccion import TOLERANCIA_MAE
from .transformar import a_mM, estandarizar
from .vistas import ABSTENCION, ESPECIFICA, MEDIANA, MEDIDO, METODOS, grafico, numero, tabla, texto


class Caso:
    def __init__(self, consulta, salida=RESULTADOS):
        self.base = Base()
        self.y = resolver(self.base, consulta)
        self.nombre = self.base.series.at[self.y, "etiqueta"]
        self.identidad = identidad(self.base, self.y)
        self.muestras = disponibilidad(self.base, self.y)
        self.principal = self.muestras.loc[self.base.principal].copy()
        self.elegibles = (
            self.principal.candidata
            & self.principal.observado_mM.isna()
            & (self.identidad != "requiere_revision")
        )
        self.directorio = None
        self.info = {}
        if self.elegibles.any():
            self.directorio = estudiar(self.y, base=self.base, salida=salida)
            self.info = json.loads(
                (self.directorio / "metodologia_seleccionada.json").read_text(encoding="utf8")
            )

    def csv(self, nombre):
        return pd.read_csv(self.directorio / nombre)

    def disponible(self):
        if self.directorio is None:
            texto(
                "La serie no tiene faltantes autorizados en Ishii principal. Esta etapa de la aplicación no procede."
            )
        return self.directorio is not None


def caracterizar(c, figuras):
    p = c.principal
    ficha = c.base.fichas.loc[
        c.base.fichas.serie_modelo.eq(c.y), ["variable", "fuente", "etiqueta", "protocolo"]
    ]
    tabla(
        ficha,
        {
            "variable": "Serie de origen",
            "fuente": "Fuente",
            "etiqueta": "Etiqueta",
            "protocolo": "Ensayo",
        },
    )
    texto(f"**{c.nombre}** · `{c.y}` · identidad analítica: {c.identidad.replace('_', ' ')}.")
    tabla(
        pd.DataFrame(
            [
                {
                    "Cohorte": co,
                    "Cultivos": len(g),
                    "Positivos": g.observado_mM.gt(0).sum(),
                    "Ceros medidos": g.observado_mM.eq(0).sum(),
                    "No detecciones": g.codigo_original.eq("not_detected_unspecified").sum(),
                    "Sin valor físico": g.observado_mM.isna().sum(),
                }
                for co, g in c.muestras.groupby("cohorte")
            ]
        )
    )
    t = p.sort_values(["grupo"]).assign(elegible=c.elegibles)
    estados = np.select(
        [t.observado_mM.gt(0), t.observado_mM.eq(0), t.elegible],
        ["Medición positiva", "Cero medido", "Faltante elegible"],
        default="Otro estado",
    )
    opciones = {
        "Medición positiva": MEDIDO,
        "Cero medido": "#765c87",
        "Faltante elegible": "#e3a44d",
        "Otro estado": ABSTENCION,
    }
    fig, ax = grafico("Estado experimental de cada cultivo · " + c.nombre, 11, 3.0)
    marcas = {"Medición positiva": "o", "Cero medido": "D", "Faltante elegible": "s", "Otro estado": "X"}
    for est, color in opciones.items():
        posiciones = np.flatnonzero(estados == est)
        if len(posiciones):
            ax.scatter(
                posiciones, np.zeros(len(posiciones)), marker=marcas[est], s=70, color=color, label=est
            )
    ax.set_xticks(
        range(len(t)),
        [f"{m} · {g}" for m, g in zip(t.index, t.grupo)],
        rotation=65,
        ha="right",
        fontsize=8,
    )
    ax.set(yticks=[], ylim=(-1, 1), xlabel="Cultivo · perturbación")
    ax.legend(loc="upper center", ncol=3, frameon=False)
    n = int(c.elegibles.sum())
    figuras.mostrar(
        fig,
        "01_serie_y_cultivos",
        f"En Ishii principal hay {p.observado_mM.gt(0).sum()} positivos, "
        f"{n} faltantes elegibles y {int(p.observado_mM.isna().sum()) - n} ausencias no elegibles. "
        "Se exige una no detección documentada, algún positivo en la serie e identidad admisible. "
        "MMC2 aporta donantes únicamente si existe homologación y soporte.",
    )
    tabla(
        t.assign(positiva=t.observado_mM.gt(0))
        .groupby("grupo")
        .agg(cultivos=("cultivo", "size"), positivos=("positiva", "sum"), elegibles=("elegible", "sum"))
        .reset_index()
    )


def escalas(c, figuras):
    b, y = c.base, c.y
    tr, te = next(particiones(b.principal, b.meta.grupo, 5))
    z, mu, sd = estandarizar(b.x[[y]], tr)
    texto(
        f"La matriz física reúne {len(b.fisica)} cultivos × {len(b.fisica.columns)} series y variables. "
        f"El ejemplo usa la fuente A del primer bloque: {len(tr)} cultivos de entrenamiento y {len(te)} reservados."
    )
    if y not in mu:
        texto(
            "En este entrenamiento el objetivo carece de variación positiva suficiente para ajustar una escala. "
            "No se puede invertir una predicción estandarizada para este bloque."
        )
        return
    x = b.fisica.loc[tr, y]
    log = b.x.loc[tr, y]
    fig, axs = grafico(
        "Las mismas observaciones en tres escalas · entrenamiento externo 0", 11, 3.6, columnas=3
    )
    for ax, v, titulo, unidad in zip(
        axs,
        [x[x > 0], log, z.loc[tr, y]],
        ["Concentración física", "Logaritmo natural", "Estandarización"],
        ["mM", "ln(C / 1 mM)", "z (adimensional)"],
    ):
        vals = v.dropna().sort_values()
        ax.step(vals, np.arange(1, len(vals) + 1) / len(vals), where="post", color=MEDIDO)
        ax.set(title=titulo, xlabel=unidad, ylabel="Fracción acumulada", ylim=(0, 1.05))
    caso = z.loc[te, y].dropna()
    caso = caso if len(caso) else z.loc[tr, y].dropna()
    m = caso.index[0]
    rec = a_mM(caso.iloc[0], mu[y], sd[y]).item()
    figuras.mostrar(
        fig,
        "02_transformaciones",
        f"Participan {log.notna().sum()} positivos. Para {m}, "
        f"z = {numero(caso.iloc[0])}, media log = {numero(mu[y])} y escala log = {numero(sd[y])}. "
        f"La inversión exp(media + escala × z) recupera {numero(rec, 5)} mM "
        f"(medición {numero(b.fisica.at[m, y], 5)} mM). El ejemplo verifica la escala sobre una medición.",
    )


def predictores(c, figuras):
    if not c.disponible():
        return
    s = c.csv("spearman.csv")
    incluidos = s.motivo_exploratorio.eq("incluido en la jerarquía reajustada")
    orden = s.assign(incluido=incluidos).sort_values(["incluido", "puntaje"], ascending=False)
    t = orden[orden.rho.notna() & ~orden.predictor.isin(c.base.incompatibles(c.y))].head(8).copy()
    tabla(
        orden.motivo_exploratorio.value_counts()
        .rename_axis("Decisión exploratoria")
        .reset_index(name="Predictores")
    )
    campos = [
        "etiqueta",
        "predictor",
        "familia",
        "rho",
        "n_pares",
        "n_ishii_principal",
        "n_huecos_con_atributo",
        "n_huecos",
        "motivo_exploratorio",
    ]
    tabla(t[campos])
    if t.empty:
        texto("Sin asociaciones estimables con variación y observaciones conjuntas.")
        return
    t = t.iloc[::-1]
    fig, ax = grafico("Asociación exploratoria y selección final · " + c.nombre, 10, 4.4)
    etiqueta = [shorten(str(n), width=44, placeholder="…") for n in t.etiqueta]
    barras = ax.barh(range(len(t)), t.rho, color=np.where(t.incluido, ESPECIFICA, ABSTENCION))
    for barra, incluido in zip(barras, t.incluido):
        if not incluido:
            barra.set_hatch("//")
    ax.axvline(0, color="#45505a", lw=0.8)
    ax.set_yticks(range(len(t)), etiqueta)
    ax.set(xlim=(-1.04, 1.04), xlabel="Correlación de Spearman (ρ)")
    ax.legend(
        handles=[
            Patch(color=ESPECIFICA, label="En la jerarquía final"),
            Patch(facecolor=ABSTENCION, hatch="//", label="Solo exploratorio"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        ncol=2,
        frameon=False,
    )
    figuras.mostrar(
        fig,
        "03_asociaciones",
        f"Se muestran {len(t)} candidatos priorizando los elegidos. "
        f"La jerarquía final usa {incluidos.sum()} predictores distintos. El número de pares y la disponibilidad en huecos figuran en la tabla.",
    )
    focal = t.iloc[-1]
    b = c.base
    xy = b.fisica[[focal.predictor, c.y]].where(b.x[[focal.predictor, c.y]].notna()).dropna()
    fig, ax = grafico(f"Mediciones simultáneas · {c.nombre}", 7, 4)
    marcadores = ["o", "s", "^"]
    for i, (co, g) in enumerate(xy.join(b.meta.cohorte).groupby("cohorte")):
        ax.scatter(
            g[focal.predictor], g[c.y], marker=marcadores[i % 3], label=f"{co} (n={len(g)})", alpha=0.8
        )
    ax.set(xlabel=f"{focal.etiqueta} ({focal.unidad_comparable})", ylabel=f"{c.nombre} (mM)")
    ax.legend(fontsize=8, frameon=False)
    figuras.mostrar(
        fig,
        "03_pares_experimentales",
        f"Cada punto corresponde a dos mediciones del mismo cultivo. "
        f"ρ exploratorio = {numero(focal.rho, 2)}. La capacidad de predecir se evalúa al reservar perturbaciones.",
    )


def aporte(c):
    if c.directorio is None:
        return
    ev = c.csv("evidencia_incremental.csv")
    cols = {
        "informacion": "Fuente o familia",
        "usada": "En la jerarquía",
        "conclusion": "Conclusión registrada",
        "n_comunes": "Positivos comunes",
        "delta_MAE_pct": "Cambio del MAE (%)",
        "delta_cobertura": "Cambio de cobertura",
    }
    tabla(ev[list(cols)], cols)
    texto(
        "Los contrastes comparan configuraciones en los mismos positivos externos. Una opción puede aportar cobertura en otros cultivos aunque su MAE pareado sea parecido."
    )


def metodos(c):
    if not c.disponible():
        return
    r = c.csv("seleccion_interna_final.csv")
    g = (
        r.groupby("metodo")
        .agg(
            configuraciones=("id", "size"),
            con_respuesta=("n", lambda a: a.gt(0).sum()),
            admisibles=("motivo_base", lambda a: a.eq("admisible").sum()),
            elegidas=("orden_tolerancia_5", "count"),
        )
        .reindex(METODOS)
    )
    tabla(g.rename(index=METODOS).rename_axis("Método").reset_index())
    texto(
        f"En {c.nombre} se contrastaron {len(r)} combinaciones de fuente, panel, método y tamaño. "
        "La selección final puede incluir cero, una o varias configuraciones."
    )


def validacion(c, figuras):
    b = c.base
    externos = list(particiones(b.principal, b.meta.grupo, 5))
    tr, te = externos[0]
    internos = list(particiones(tr, b.meta.grupo, 3))
    grupos = b.meta.loc[b.principal, "grupo"].sort_values()
    lista = list(grupos.unique())
    mat = np.zeros((1 + len(internos), len(lista)), int)
    for j, g in enumerate(lista):
        if g in set(b.meta.loc[te, "grupo"]):
            mat[:, j] = 2
        else:
            for i, (_, v) in enumerate(internos, 1):
                if g in set(b.meta.loc[v, "grupo"]):
                    mat[i, j] = 1
    fig, ax = grafico("Una perturbación pertenece a una sola partición dentro de cada división", 11, 3.8)
    ax.imshow(
        mat,
        aspect="auto",
        interpolation="nearest",
        cmap=ListedColormap([MEDIDO, "#d4a153", "#9b596b"]),
        vmin=-0.5,
        vmax=2.5,
    )
    ax.set_xticks(range(len(lista)), lista, rotation=60, ha="right")
    ax.set_yticks(range(4), ["Externo 0", "Interno 0", "Interno 1", "Interno 2"])
    ax.legend(
        handles=[
            Patch(color=color, label=k)
            for k, color in [
                ("Entrenamiento", MEDIDO),
                ("Validación interna", "#d4a153"),
                ("Reserva externa", "#9b596b"),
            ]
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        ncol=3,
        frameon=False,
        fontsize=9,
    )
    ax.set_xlabel("Perturbación experimental")
    figuras.mostrar(
        fig,
        "05_particiones_agrupadas",
        f"Se ilustra el bloque externo 0. Los {len(te)} cultivos reservados "
        "quedan fuera de las tres particiones internas, del ranking y del ajuste de escalas y modelos.",
    )
    tabla(
        pd.DataFrame(
            [
                {
                    "Bloque": i,
                    "Entrenamiento": len(a),
                    "Reserva": len(v),
                    "Perturbaciones reservadas": ", ".join(sorted(set(b.meta.loc[v, "grupo"]))),
                    "Positivos ocultados": b.fisica.loc[v, c.y].gt(0).sum(),
                    "Faltantes reales elegibles": c.elegibles.loc[v].sum(),
                }
                for i, (a, v) in enumerate(externos)
            ]
        )
    )


def decision(c, figuras, mostrar_todas=False):
    if not c.disponible():
        return
    r = c.csv("seleccion_interna_final.csv")
    j = c.info
    plan_ids = [op["id"] for op in j["jerarquia"]]
    plan = r.set_index("id", drop=False).loc[plan_ids].reset_index(drop=True)
    ref = j.get("referencia_interna")
    dentro = r.cumple_5.eq(True)
    fig, ax = grafico("Cómo se elige y aplica la jerarquía · " + c.nombre, 10, 5.5)
    ax.axis("off")
    pasos = [
        (0.5, 0.89, f"Configuraciones evaluadas · {len(r)}"),
        (0.5, 0.67, f"Con soporte y cobertura interna · {r.motivo_base.eq('admisible').sum()}"),
        (0.5, 0.45, f"Dentro del margen en núcleo común y pares · {dentro.sum()}"),
        (0.5, 0.23, f"Reajuste y orden de aplicación · {len(plan)} opciones"),
        (0.21, 0.025, "Opción disponible → estimación"),
        (0.79, 0.025, "Sin opción → abstención"),
    ]
    for x, y, label in pasos:
        ax.text(
            x,
            y,
            label,
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=10,
            bbox=dict(boxstyle="round,pad=.5", fc="#e6f1f1" if y > 0.03 else "#f0f2f5", ec="#638087"),
        )
    for i, k in [(0, 1), (1, 2), (2, 3), (3, 4), (3, 5)]:
        x, y, _ = pasos[i]
        xx, yy, _ = pasos[k]
        ax.annotate(
            "",
            xy=(xx, yy + 0.052),
            xytext=(x, y - 0.055),
            xycoords="axes fraction",
            arrowprops=dict(arrowstyle="->", color="#49656c"),
        )
    figuras.mostrar(
        fig,
        "06_decision",
        f"Referencia interna: {ref or 'sin referencia admisible'}. La banda "
        f"del {100 * TOLERANCIA_MAE:.0f} % se contrasta sobre el núcleo común, los pares de cada alternativa "
        "y la jerarquía completa. Entre planes que cumplen se da prioridad a cubrir faltantes con predictores.",
    )
    breve = pd.concat(
        [plan, r[r.id.eq(ref)], r[~r.id.isin(plan.id)].sort_values("MAE_mM").head(4)]
    ).drop_duplicates("id")
    visibles = r if mostrar_todas else breve
    tabla(
        visibles[
            ["id", "orden_tolerancia_5", "n", "intentos", "cobertura", "MAE_mM", "motivo", "reajuste"]
        ]
    )
    tabla(
        visibles[
            [
                "id",
                "n_nucleo",
                "MAE_nucleo_mM",
                "pares_ref",
                "MAE_ref_pareado_mM",
                "MAE_alt_pareado_mM",
                "limite_5_mM",
                "huecos_con_respuesta",
            ]
        ]
    )
    tabla(r.motivo.value_counts().rename_axis("Decisión registrada").reset_index(name="Configuraciones"))
    contraste = j.get("jerarquia_vs_referencia_interna") or {}
    texto(
        f"Orden aplicado: {' → '.join(plan.id) or 'sin regla admisible'}. En los "
        f"{contraste.get('n_comunes', 0)} positivos internos comunes, MAE del plan = "
        f"{numero(contraste.get('MAE_alt_mM'))} mM y de la referencia = {numero(contraste.get('MAE_ref_mM'))} mM. "
        "El MAE de cada configuración puede usar un número distinto de observaciones. La comparación pareada y la cobertura "
        "explican por qué el menor valor de esa columna puede quedar fuera de la jerarquía."
    )


def evaluacion(c, figuras):
    if not c.disponible():
        return
    from .informe_estudio import metricas

    v = c.csv("validacion.csv")
    a = c.csv("predicciones_configuraciones.csv.gz")
    ids = [CONTROL.id, "A/C1/knn/1/k3", "A/C1/ols/1", "A/C1/iterativo/1"]
    filas = []
    claves = ["muestra", "bloque", "grupo", "verdad_mM"]
    for clave in ids:
        alt = a[a.id.eq(clave)]
        par = v.dropna(subset=["pred_mM"])[claves].merge(
            alt.dropna(subset=["pred_mM"])[claves], validate="one_to_one"
        )
        for titulo, completo in [("Regla", v), (clave, alt)]:
            met = metricas(par.merge(completo, on=claves, validate="one_to_one"))
            filas.append(
                {
                    "Contraste": clave,
                    "Evaluado": titulo,
                    "Ocultadas": len(completo),
                    "Predicciones totales": completo.pred_mM.notna().sum(),
                    "Cobertura total": completo.pred_mM.notna().mean(),
                    "Pares del contraste": met["n"],
                    **{k: met[k] for k in ["MAE_mM", "RMSE_mM", "R2_mM", "sesgo_mM"]},
                }
            )
    tabla(pd.DataFrame(filas))
    med = a[a.id.eq(CONTROL.id)]
    par = (
        v[claves + ["pred_mM"]]
        .merge(
            med[claves + ["pred_mM"]], on=claves, suffixes=("_regla", "_mediana"), validate="one_to_one"
        )
        .dropna()
    )
    if par.empty:
        texto(
            "Sin predicciones pareadas con la mediana. No hay error externo estimable para este contraste."
        )
        return
    fig, (ax, bx) = grafico(
        "Validación externa sobre positivos ocultados · " + c.nombre, 11, 4.1, columnas=2
    )
    for k, col, m in [("regla", ESPECIFICA, "o"), ("mediana", MEDIANA, "s")]:
        vals = par["pred_mM_" + k]
        ax.scatter(par.verdad_mM, vals, label=k.capitalize(), color=col, marker=m, s=30, alpha=0.75)
        mae = vals.sub(par.verdad_mM).abs().groupby(par.bloque).mean()
        bx.plot(mae.index, mae, color=col, marker=m, label=k.capitalize())
    lim = par[["verdad_mM", "pred_mM_regla", "pred_mM_mediana"]].to_numpy()
    ax.plot(
        [lim.min(), lim.max()], [lim.min(), lim.max()], ls="--", color=MEDIDO, lw=1, label="Identidad"
    )
    ax.set(xlabel="Concentración experimental (mM)", ylabel="Predicción (mM)")
    bx.set(xlabel="Bloque externo", ylabel="MAE pareado (mM)", xticks=sorted(v.bloque.unique()))
    ax.legend(frameon=False, fontsize=8)
    figuras.mostrar(
        fig,
        "07_evaluacion_externa",
        f"Los dos métodos se comparan sobre {len(par)} de {len(v)} positivos ocultados. "
        "Alejarse de la diagonal indica mayor error. Los bloques sin pares carecen de un MAE observable.",
    )


def politicas(c):
    if c.directorio is None:
        return
    comp = c.csv("comparacion_protocolos.csv")
    cols = {
        "protocolo": "Política",
        "n": "Positivos respondidos",
        "intentos": "Positivos ocultos",
        "MAE_mM": "MAE en sus respuestas (mM)",
        "especificas": "Específicas reales",
        "generales": "Medianas reales",
        "pendientes": "Faltantes pendientes",
    }
    tabla(comp[list(cols)], cols)
    efectos = c.csv("efecto_tolerancia.csv")
    contraste = efectos[(efectos.alternativa == "tolerancia_5") & (efectos.referencia == "menor_mae")]
    if not contraste.empty:
        f = contraste.iloc[0]
        texto(
            f"Al pasar de 0 % a 5 % de tolerancia, el cambio neto fue de {int(f.delta_reales):+d} celdas reales "
            f"y {int(f.delta_especificas):+d} estimaciones específicas. En {int(f.n_comunes)} pares externos el cambio "
            f"de MAE fue de {numero(f.delta_MAE_mM, 5)} mM. El margen se aplicó en el entrenamiento interno."
        )


def incertidumbre(c, figuras):
    if not c.disponible():
        return
    v = c.csv("validacion.csv")
    final = c.csv("serie_final.csv").query("cohorte=='Ishii_principal' and candidata")
    inter = v.dropna(subset=["inferior_mM", "superior_mM", "verdad_mM", "sigma_z"])
    reglas = [("Jerarquía externa", inter)]
    if inter.empty:
        texto(
            "La jerarquía externa no emitió intervalos predictivos. La cobertura observada de sus intervalos es indefinida."
        )
        alt = c.info.get("incertidumbre_bayes_ejemplo")
        if alt:
            todas = c.csv("predicciones_configuraciones.csv.gz")
            reglas.append(
                (
                    "Alternativa diagnóstica " + alt["id"],
                    todas[todas.id.eq(alt["id"])].dropna(
                        subset=["inferior_mM", "superior_mM", "verdad_mM", "sigma_z"]
                    ),
                )
            )
    for etiqueta, t in reglas:
        if t.empty:
            continue
        t = t.sort_values(["bloque", "muestra"]).reset_index(drop=True)
        ok = t.verdad_mM.between(t.inferior_mM, t.superior_mM)
        fig, ax = grafico(etiqueta + " · intervalo predictivo nominal del 90 %", 10.2, 4)
        xx = np.arange(len(t))
        ax.vlines(xx, t.inferior_mM, t.superior_mM, color=ESPECIFICA, lw=2, label="Intervalo predictivo")
        ax.scatter(xx, t.pred_mM, color=ESPECIFICA, marker="o", label="Predicción")
        ax.scatter(xx, t.verdad_mM, color=MEDIDO, marker="x", label="Medición oculta")
        ax.set_xticks(
            xx, [f"{b} · {m}" for b, m in zip(t.bloque, t.muestra)], rotation=65, ha="right", fontsize=8
        )
        ax.set(xlabel="Bloque externo · cultivo", ylabel="Concentración (mM)")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), frameon=False, ncol=3, fontsize=8)
        figuras.mostrar(
            fig,
            "08_intervalos_externos",
            f"{etiqueta}: {ok.sum()}/{len(t)} verdades dentro del intervalo "
            f"({numero(100 * ok.mean(), 1)} % observado). El denominador excluye las predicciones sin intervalo.",
        )
        tabla(
            t[
                [
                    "muestra",
                    "bloque",
                    "pred_mM",
                    "sigma_z",
                    "sigma_log",
                    "inferior_mM",
                    "superior_mM",
                    "verdad_mM",
                ]
            ]
        )
    finales = final.dropna(subset=["pred_mM", "inferior_mM", "superior_mM", "sigma_z"])
    if not finales.empty:
        fig, ax = grafico("Faltantes reales con intervalo predictivo · " + c.nombre, 8.6, 3.6)
        xx = np.arange(len(finales))
        ax.vlines(
            xx,
            finales.inferior_mM,
            finales.superior_mM,
            color=ESPECIFICA,
            lw=3,
            label="Intervalo nominal del 90 %",
        )
        ax.scatter(xx, finales.pred_mM, color=MEDIDO, zorder=3, label="Centro predicho")
        ax.set_xticks(xx, finales.muestra, rotation=45 if len(finales) > 8 else 0)
        ax.set(xlabel="Cultivo con una no detección elegible", ylabel="Concentración (mM)")
        ax.margins(x=0.15)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=2, frameon=False, fontsize=9)
        figuras.mostrar(
            fig,
            "08_intervalos_aplicados",
            f"{len(finales)} de {len(final)} faltantes recibieron un intervalo nativo. "
            "La concentración real de estas celdas es desconocida. La calibración se estudia con positivos ocultados.",
        )
    datos = []
    for f in final.itertuples():
        for pred, vp in json.loads(
            f.soporte_predictores if isinstance(f.soporte_predictores, str) else "{}"
        ).items():
            datos.append({"Cultivo": f.muestra, "Predictor": pred, **vp})
    if datos:
        tabla(pd.DataFrame(datos))
        texto(
            "El mínimo, máximo y percentiles 10 y 90 corresponden a donantes compatibles del ajuste final. "
            "Una salida del rango alerta sobre extrapolación. Es un diagnóstico adicional a la incertidumbre posterior."
        )
    else:
        texto(
            "No hubo una aplicación con predictores y donantes que permita informar rangos en los faltantes reales."
        )
    mw = c.csv("mannwhitney.csv")
    tabla(mw.groupby(["contraste", "estado"], dropna=False).size().rename("Predictores").reset_index())
    elegidos = mw[mw.en_jerarquia]
    if len(elegidos):
        tabla(
            elegidos[
                [
                    "contraste",
                    "predictor",
                    "n_grupos_A",
                    "n_grupos_B",
                    "U",
                    "p",
                    "q_BH",
                    "r_biserial",
                    "estado",
                ]
            ]
        )
    texto(
        "Mann–Whitney compara las distribuciones de predictores en perturbaciones donantes y candidatas con soporte. "
        "El estadístico U, p y q ajustada por comparaciones múltiples son diagnósticos de comparabilidad. "
        "La validación interna decide la jerarquía."
    )


def aplicacion(c, figuras):
    if not c.disponible():
        return
    t = c.csv("serie_final.csv").query("cohorte=='Ishii_principal'").sort_values(["grupo", "muestra"])
    f = t[t.candidata].copy()
    tabla(
        f[
            [
                "muestra",
                "grupo",
                "estado",
                "metodo",
                "prioridad",
                "atributos",
                "pred_mM",
                "sigma_z",
                "sigma_log",
                "inferior_mM",
                "superior_mM",
                "n_fuera_rango",
                "advertencia",
                "motivo",
            ]
        ]
    )
    stats = c.csv("estadisticas_pre_post.csv")
    tabla(
        stats[
            stats.escala.eq("mM")
            & stats.etapa.isin(["pre", "post_especificas", "post_medianas", "post"])
        ][["etapa", "n", "faltantes", "media", "mediana", "sd", "iqr", "minimo", "maximo"]].replace(
            {
                "etapa": {
                    "pre": "Mediciones",
                    "post_especificas": "Mediciones + específicas",
                    "post_medianas": "Mediciones + medianas",
                    "post": "Serie final",
                }
            }
        ),
        {
            "etapa": "Valores incluidos",
            "media": "Media (mM)",
            "mediana": "Mediana (mM)",
            "sd": "Desv. estándar (mM)",
            "iqr": "Rango intercuartílico (mM)",
            "minimo": "Mínimo (mM)",
            "maximo": "Máximo (mM)",
        },
    )
    fig, (ax, bx) = grafico(
        "Distribución antes y después y origen de cada valor · " + c.nombre, 12, 4.7, columnas=2
    )
    for vals, label, color, estilo in [
        (t.observado_mM, "Mediciones", MEDIDO, "-"),
        (t.final_mM, "Mediciones e imputaciones", ESPECIFICA, "--"),
    ]:
        orden = vals.dropna().sort_values().to_numpy()
        if len(orden):
            ax.step(
                orden,
                np.arange(1, len(orden) + 1) / len(orden),
                where="post",
                color=color,
                ls=estilo,
                label=f"{label} (n={len(orden)})",
            )
    ax.set(xlabel="Concentración (mM)", ylabel="Fracción acumulada", ylim=(0, 1.03))
    ax.legend(frameon=False, fontsize=8)
    t = t.reset_index(drop=True)
    for estado, color, marca, leyenda in [
        ("experimental", MEDIDO, "o", "Experimental"),
        ("estimacion_especifica", ESPECIFICA, "^", "Específica"),
        ("sustitucion_general", MEDIANA, "s", "Mediana"),
        ("abstencion", ABSTENCION, "x", "Abstención"),
    ]:
        sub = t[t.estado.eq(estado)]
        if sub.empty:
            continue
        if estado == "abstencion":
            bx.scatter(
                sub.index,
                [0.035] * len(sub),
                transform=bx.get_xaxis_transform(),
                color=color,
                marker=marca,
                label=leyenda + " (sin valor)",
            )
        else:
            bx.scatter(sub.index, sub.final_mM, color=color, marker=marca, label=leyenda)
    bx.set_xticks(t.index, t.muestra, rotation=90, fontsize=7)
    bx.set(xlabel="Cultivo de Ishii", ylabel="Concentración (mM)")
    bx.legend(frameon=False, fontsize=8)
    figuras.mostrar(
        fig,
        "09_antes_y_despues",
        f"Se estimaron {int(f.pred_mM.notna().sum())} de {len(f)} faltantes reales. "
        "La ECDF normaliza por el tamaño de cada muestra. El rango y la dispersión describen la distribución marginal. "
        "La exactitud de una imputación individual sigue sin observarse.",
    )


def conclusion(c):
    if not c.directorio:
        texto(
            f"**{c.nombre}.** Hay {int(c.principal.observado_mM.gt(0).sum())} cultivos positivos y "
            f"{int(c.elegibles.sum())} faltantes elegibles. El criterio de cohorte, identidad y detección no autoriza imputaciones en esta serie."
        )
        return
    j = c.info
    plan = j["jerarquia"]
    orden = " → ".join(r["id"] for r in plan) or "ninguna configuración admisible"
    attrs = list(dict.fromkeys(v for r in plan for v in r["ajuste"].get("atributos", [])))
    ev, ap = j["evaluacion_externa"], j["aplicacion"]
    rech = [
        (k, n)
        for k, n in sorted(j["motivos_descarte"].items(), key=lambda t: -t[1])
        if k != "seleccionada"
    ]
    texto(
        f"**{c.nombre}.** La decisión final fue {orden}. Los predictores utilizados fueron "
        f"{', '.join(attrs) if attrs else 'ninguno'}. La referencia usada en el contraste interno fue "
        f"{j.get('referencia_interna') or 'indeterminada'}. El protocolo exige soporte, comparabilidad interna "
        f"y cumplimiento del margen. Los motivos de descarte más frecuentes fueron "
        f"{', '.join(f'{k.replace(chr(95), chr(32))} ({n})' for k, n in rech[:3]) or 'ninguno'}."
    )
    texto(
        f"**Aplicación y alcance.** De {ap['candidatas']} faltantes, {ap['especificas']} recibieron una estimación "
        f"específica y {ap['generales']} una mediana. En validación externa hubo {ev['n']}/{ev['intentos']} "
        f"respuestas, con MAE de {numero(ev['MAE_mM'])} mM. Los intervalos se evaluaron en {ev['n_intervalos']} "
        "predicciones. Un cultivo debe quedar sin estimación si falla el soporte de todas las opciones admisibles. "
        "Las métricas externas describen positivos ocultados y dependen de las perturbaciones representadas."
    )
