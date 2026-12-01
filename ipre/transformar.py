"""Log natural y escala por columna. Los índices separan entrenamiento y consulta."""
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler


def logaritmo(valores):
    if np.isinf(valores.to_numpy()).any():
        raise ValueError("Valor infinito en una serie")
    return np.log(valores.where(valores > 0))


class EscalaLog:
    def fit(self, entrenamiento):
        log = logaritmo(entrenamiento)
        self.columnas = log.columns.copy()
        self.activas = log.columns[log.nunique() > 1]
        if self.activas.empty:
            raise ValueError("Ninguna serie con variación en entrenamiento")
        self.escalador = StandardScaler().fit(log[self.activas])
        self.parametros = pd.DataFrame({
            "n_positivos": log.count(), "n_distintos": log.nunique(),
            "media_log": np.nan, "escala_log": np.nan,
        })
        self.parametros.loc[self.activas, "media_log"] = self.escalador.mean_
        self.parametros.loc[self.activas, "escala_log"] = self.escalador.scale_
        return self

    def transform(self, valores):
        log = logaritmo(valores.loc[:, self.columnas])
        salida = log * np.nan
        salida[self.activas] = self.escalador.transform(log[self.activas])
        return salida

    def inverse_transform(self, z):
        salida = z.loc[:, self.columnas].copy() * np.nan
        salida[self.activas] = np.exp(self.escalador.inverse_transform(z[self.activas]))
        return salida


def preparar_particion(x, entrenamiento, prueba, ocultar):
    """Oculta primero las consultas. Una fila de prueba nunca participa en fit."""
    tr, te = pd.Index(entrenamiento), pd.Index(prueba)
    if not tr.is_unique or not te.is_unique or len(tr.intersection(te)):
        raise ValueError("Los conjuntos deben ser disjuntos y sin duplicados")
    consulta = x.loc[te]
    if not ocultar.index.equals(consulta.index) or not ocultar.columns.equals(x.columns):
        raise ValueError("La máscara debe coincidir con las filas y columnas de prueba")
    if not ocultar.dtypes.eq(bool).all() or (ocultar & ~consulta.gt(0)).any().any():
        raise ValueError("Solo se evalúan mediciones originales positivas")
    escala = EscalaLog().fit(x.loc[tr])
    return escala, escala.transform(x.loc[tr]), escala.transform(consulta.mask(ocultar))


def unidades_publicadas(comparable, diccionario, muestras):
    """Deshace la homologación en mM sin replicar valores en la fuente equivocada."""
    original = pd.DataFrame(np.nan, index=comparable.index, columns=diccionario.index)
    for variable, ficha in diccionario.iterrows():
        ids = muestras.index[muestras.dataset_id.eq(ficha.fuente)].intersection(comparable.index)
        if ficha.serie_modelo in comparable:
            original.loc[ids, variable] = comparable.loc[ids, ficha.serie_modelo] * ficha.divisor
    return original
