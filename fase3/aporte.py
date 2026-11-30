"""Qué información aporta una alternativa, aprendido solo en las tres particiones internas."""
import numpy as np
import pandas as pd

from .diseno import BASE, CLAVES, MIN_G, MIN_N, REFERENCIAS
from .regla import evidencia, leer, radio


def juzgar(verdad, alternativa, referencia, grupos, cultivos, bloques):
    """Cobertura frente al comparador y error en las mismas máscaras; abstenerse no es error cero."""
    a, b = np.isfinite(alternativa), np.isfinite(referencia)
    comun = a & b
    nref = len(np.unique(cultivos[b]))
    n, ng, nb, gana, delta, se = 0, 0, 0, 0, np.nan, np.nan
    rad = np.nan
    if comun.any():
        err = np.abs(alternativa[comun] - verdad[comun])
        dif = err - np.abs(referencia[comun] - verdad[comun])
        g = grupos[comun]
        n, ng, nb, gana, delta, se = evidencia(dif, g, cultivos[comun], bloques[comun])
        rad = radio(err, g)
    if n < MIN_N or ng < MIN_G:
        motivo = "pocos_cultivos_o_grupos_comunes"
    elif n < .70 * nref:
        motivo = "menos_del_70pct_de_cultivos_del_comparador"
    elif nb < 2 or gana < 2 or delta >= -se - 1e-12:
        motivo = "ventaja_no_estable_entre_perturbaciones"
    elif not np.isfinite(rad):
        motivo = "intervalo_sin_calibracion_en_9_grupos"
    else:
        motivo = "ventaja_interna_con_intervalo"
    return dict(habilitada=motivo == "ventaja_interna_con_intervalo", motivo=motivo,
                cultivos_referencia=nref, cultivos_comunes=n, grupos_comunes=ng, bloques=nb,
                bloques_mejora=gana, delta_MAE_grupos_mM=delta, SE_mM=se, radio90=rad)


def aprender_aportes(fold):
    partes = [leer(f"{fold}_i{i}") for i in range(3)]
    q = pd.concat([p[0] for p in partes], ignore_index=True)
    pred = np.vstack([p[1] for p in partes])
    verdad, grupos, cultivos, bloques = (q[c].to_numpy() for c in ["verdad", "grupo", "cultivo", "fold"])
    salidas = []
    for objetivo, ix in q.groupby("objetivo", sort=False).indices.items():
        perfiles = {"todos": ix}
        perfiles.update({perfil: ix[pos] for perfil, pos in q.iloc[ix].groupby("perfil").indices.items()})
        for perfil, filas in perfiles.items():
            for clave, ref in REFERENCIAS.items():
                antes = pred[filas, CLAVES.index(ref)]
                for caso, presente, control in [("comun", True, ref), ("extension", False, BASE)]:
                    # Si el panel de referencia no responde, el comparador disponible es la mediana.
                    f = filas[np.isfinite(antes) == presente]
                    res = juzgar(verdad[f], pred[f, CLAVES.index(clave)], pred[f, CLAVES.index(control)],
                                 grupos[f], cultivos[f], bloques[f])
                    salidas.append(dict(fold=fold, objetivo=objetivo, perfil=perfil, clave=clave,
                                        referencia=ref, caso=caso, comparador_error=control, **res))
    return pd.DataFrame(salidas)
