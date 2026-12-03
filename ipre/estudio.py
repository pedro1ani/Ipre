"""El ajuste y las consultas de una partición solo manejan un objetivo."""
import json
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

from .asociaciones import paneles, vector
from .referencias import estimar
from .transformar import CAMPOS_INTERVALO, a_mM, estandarizar, intervalo_nativo

FAMILIAS = {
    "C1": ("metabolitos",), "C2": ("proteinas",), "C3": ("flujos",),
    "C4": ("ARNm",), "C5": ("otras",), "C6": ("metabolitos", "proteinas"),
    "C7": ("metabolitos", "flujos"), "C8": ("metabolitos", "ARNm"),
    "C9a": ("metabolitos", "proteinas", "flujos"),
    "C9b": ("metabolitos", "ARNm", "otras"),
}
METODOS = [("ols", 0), ("knn", 3), ("knn", 5), ("iterativo", 0)]


@dataclass(frozen=True, order=True)
class Opcion:
    fuente: str
    panel: str
    p: int
    metodo: str
    k: int = 0

    @property
    def id(self):
        return f"{self.fuente}/{self.panel}/{self.metodo}/{self.p}" + (f"/k{self.k}" if self.k else "")

    def en(self, fuente):
        return Opcion(fuente, self.panel, self.p, self.metodo, self.k)


def opciones():
    for fuente in ["A", "B"]:
        yield Opcion(fuente, "C0", 0, "mediana")
        for panel, familias in FAMILIAS.items():
            for p in ([1, 2] if len(familias) == 1 else [len(familias)]):
                for metodo, k in METODOS:
                    yield Opcion(fuente, panel, p, metodo, k)


OPCIONES = tuple(opciones())
POR_ID = {o.id: o for o in OPCIONES}
MEDIANA = Opcion("A", "C0", 0, "mediana")


def particiones(ids, grupos, n):
    for a, b in GroupKFold(n_splits=n).split(ids, groups=grupos.loc[ids]):
        tr, te = ids[a], ids[b]
        if not set(grupos.loc[tr]).isdisjoint(grupos.loc[te]):
            raise ValueError("Una perturbación aparece en ambos conjuntos")
        yield tr, te


@dataclass
class Ajustes:
    pred: pd.DataFrame
    fichas: dict = field(default_factory=dict)
    soporte: dict = field(default_factory=dict)


def ajustar_particion(base, objetivo, train, prueba, *, aplicacion=False):
    if not train.isin(base.principal).all() or not prueba.isin(base.principal).all():
        raise ValueError("Las consultas y la base de entrenamiento deben identificarse en Ishii")
    if not train.intersection(prueba).empty and (
        not aplicacion or base.fisica.loc[prueba, objetivo].notna().any()
    ):
        raise ValueError("Solo una ausencia real puede consultarse en el reajuste definitivo")
    pred, fichas, soporte = {}, {}, {}
    fuente_a = None
    disp_train = base.x.loc[train]
    ausentes = base.fisica.loc[train, objetivo].isna()
    disp = disp_train.loc[ausentes if ausentes.any() else train].notna().mean()
    excluidos = base.incompatibles(objetivo)
    for fuente in ("A", "B"):
        if fuente == "B" and (not objetivo.startswith("comun:") or
                              not base.x.loc[base.gerosa, objetivo].notna().any()):
            continue
        ids = train if fuente == "A" else train.append(base.gerosa)
        if base.x.loc[train, objetivo].nunique() < 2:
            continue
        # La consulta lleva el objetivo en blanco, incluso cuando conocemos la verdad.
        bruto = base.x.loc[prueba].copy()
        bruto[objetivo] = np.nan
        # Nombres temporales permiten consultar huecos reales en los cultivos del reajuste.
        bruto.index = pd.RangeIndex(len(prueba))
        x = pd.concat([base.x.loc[ids], bruto])
        z, mu, sd = estandarizar(x, ids)
        tr = z.loc[ids]
        q = z.loc[bruto.index]
        y = tr[objetivo].to_numpy()
        if fuente == "A":
            fuente_a = tr, q, y, mu[objetivo], sd[objetivo]
        rank = vector(base.x.loc[ids], objetivo, train, base.gerosa, disp).join(base.series.familia)
        validas = (rank.n_ishii >= 4) & rank.rho.notna() & (rank.disponibilidad > 0)
        if fuente == "B":
            validas &= rank.n_gerosa > 0
        rank = rank[validas & ~rank.index.isin(excluidos)]
        panel = {(nombre, p): cols for nombre, p, cols in paneles(tr, rank, FAMILIAS)}
        panel[("C0", 0)] = ()
        for op in (o for o in OPCIONES if o.fuente == fuente):
            cols = list(panel[(op.panel, op.p)])
            ger = tr.index.isin(base.gerosa)
            datos_x = tr[cols].to_numpy()
            ger_ok = ger & np.isfinite(y) & np.isfinite(datos_x).all(axis=1)
            motivo = None
            if len(cols) != op.p:
                motivo = "sin_panel_con_pares_disponibilidad_y_no_redundancia"
            elif fuente == "B" and not ger_ok.any():
                motivo = "sin_donante_MMC2_compatible"
            if motivo:
                fichas[op.id] = {"motivo": motivo, "atributos": cols}
                continue
            ajuste = estimar(op.metodo, op.k, datos_x, y, q[cols].to_numpy(), sd[objetivo])
            if ajuste is None:
                fichas[op.id] = {"motivo": "ajuste_sin_soporte_o_mal_condicionado", "atributos": cols}
                continue
            z_pred, diag, local = ajuste
            pred[op.id] = a_mM(z_pred, mu[objetivo], sd[objetivo])
            fichas[op.id] = dict(atributos=cols, media_log=mu[objetivo], escala_log=sd[objetivo],
                                  n_gerosa_completos=int(ger_ok.sum()),
                                  pares_ishii=rank.loc[cols, "n_ishii"].tolist(),
                                  rho=rank.loc[cols, "rho"].tolist(), **diag)
            if "sigma_z" in local:
                local = dict(pred_z=z_pred, **intervalo_nativo(z_pred, local["sigma_z"], mu[objetivo], sd[objetivo]))
            if local:
                soporte[op.id] = pd.DataFrame(local, index=prueba)
            if fuente == "B" and fuente_a is not None:
                # Control experimental: mismo panel de B, método y k; solo se retiran
                # los donantes MMC2 y se reajusta la escala en Ishii. No es candidato.
                a, aq, ay, am, ass = fuente_a
                control = estimar(op.metodo, op.k, a[cols].to_numpy(), ay, aq[cols].to_numpy(), ass)
                if control is not None:
                    clave = "control:"+op.id
                    pred[clave] = a_mM(control[0], am, ass)
                    fichas[clave] = dict(atributos=cols, media_log=am, escala_log=ass, **control[1])
                    if "sigma_z" in control[2]:
                        soporte[clave] = pd.DataFrame(
                            dict(pred_z=control[0], **intervalo_nativo(control[0], control[2]["sigma_z"], am, ass)),
                            index=prueba)
    return Ajustes(pd.DataFrame(pred, index=prueba), fichas, soporte)


def validar(base, objetivo):
    """Evalúa la jerarquía entera fuera de grupo. Sus errores nunca eligen la regla final."""
    from .seleccion import aplicar, observaciones, seleccionar_tres, tras_reajuste

    externas, alternativas, decisiones, fichas, particion = [], [], [], [], []
    for bloque, (tr, te) in enumerate(particiones(base.principal, base.meta.grupo, 5)):
        planes, opciones_internas, tabla = seleccionar_tres(base, objetivo, tr)
        for i, (_, ver) in enumerate(particiones(tr, base.meta.grupo, 3)):
            particion.extend((bloque, i, s, base.meta.at[s, "grupo"]) for s in ver)
        particion.extend((bloque, "externo", s, base.meta.at[s, "grupo"]) for s in te)
        ajuste = ajustar_particion(base, objetivo, tr, te)
        planes = tras_reajuste(planes, ajuste, tabla, opciones_internas, externa=True)
        reales = observaciones(base, objetivo, te).dropna(subset=["verdad_mM"])
        for protocolo, plan in planes.items():
            usadas = aplicar(plan, ajuste, reales.index)
            usadas["motivo"] = np.where(usadas.pred_mM.notna(), "regla_interna_aplicable",
                                        "sin_regla_admisible" if not plan else "sin_predictores_o_ajuste_aplicable")
            usadas["tipo_respuesta"] = usadas.configuracion.map(
                lambda c: ("estimacion_especifica" if POR_ID[c].p else "sustitucion_general")
                if pd.notna(c) else "abstencion")
            for campo in ("media_log", "escala_log", "n"):
                valores = usadas.configuracion.map(lambda c: ajuste.fichas.get(c, {}).get(campo))
                usadas["n_entrenamiento" if campo == "n" else campo] = pd.to_numeric(valores)
            usadas["atributos"] = usadas.configuracion.map(lambda c: ajuste.fichas.get(c, {}).get("atributos"))
            usadas["fuente_entrenamiento"] = usadas.configuracion.map(
                lambda c: POR_ID[c].fuente if pd.notna(c) else None)
            externas.append(reales.join(usadas).assign(bloque=bloque, protocolo=protocolo))
        for op in OPCIONES:
            clave = op.id
            ficha = ajuste.fichas.get(clave, {"atributos": [], "motivo": "fuente_u_objetivo_sin_soporte"})
            fichas.append(dict(bloque=bloque, id=clave, **ficha))
            eventos = reales.assign(bloque=bloque, id=clave,
                                    pred_mM=ajuste.pred.reindex(reales.index).get(clave, np.nan),
                                    atributos=[ficha["atributos"]] * len(reales),
                                    n_entrenamiento=ficha.get("n", np.nan), fuente_entrenamiento=op.fuente,
                                    media_log=ficha.get("media_log", np.nan), escala_log=ficha.get("escala_log", np.nan))
            if clave in ajuste.soporte:
                eventos = eventos.join(ajuste.soporte[clave])
            alternativas.append(eventos)
            if op.fuente == "B":
                control = "control:"+clave
                ficha_control = ajuste.fichas.get(control, {})
                eventos_control = reales.assign(bloque=bloque, id=control, fuente_entrenamiento="A",
                                                atributos=[ficha["atributos"]] * len(reales),
                                                n_entrenamiento=ficha_control.get("n", np.nan),
                                                media_log=ficha_control.get("media_log", np.nan),
                                                escala_log=ficha_control.get("escala_log", np.nan),
                                                pred_mM=ajuste.pred.reindex(reales.index).get(control, np.nan))
                if control in ajuste.soporte:
                    eventos_control = eventos_control.join(ajuste.soporte[control])
                alternativas.append(eventos_control)
        decisiones.append(opciones_internas.assign(bloque=bloque))
    return (evaluar_predicciones(pd.concat(externas)), evaluar_predicciones(pd.concat(alternativas)),
            pd.concat(decisiones, ignore_index=True), pd.DataFrame(fichas),
            pd.DataFrame(particion, columns=["externo", "evaluacion", "muestra", "grupo"]))

def evaluar_predicciones(tabla):
    t = tabla.rename_axis("muestra").copy()
    for campo in CAMPOS_INTERVALO:
        if campo not in t:
            t[campo] = np.nan
    if "atributos" in t:
        t["atributos"] = t.atributos.map(lambda a: json.dumps(a, ensure_ascii=False) if isinstance(a, list) else a)
    t["residuo_mM"] = t.pred_mM - t.verdad_mM
    t["error_abs_mM"] = t.residuo_mM.abs()
    t["error_abs_log"] = (np.log(t.pred_mM) - np.log(t.verdad_mM)).abs()
    ambos = t[["verdad_mM", "inferior_mM", "superior_mM"]].notna().all(axis=1)
    t["dentro_intervalo"] = t.verdad_mM.between(t.inferior_mM, t.superior_mM).astype("boolean").where(ambos)
    return t
