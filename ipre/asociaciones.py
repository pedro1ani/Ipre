"""Asociaciones descriptivas. La validación vuelve a calcularlas en entrenamiento."""
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, t as student

from .matriz import datos


def cargar():
    traza, meta, _ = datos()
    x = traza.pivot(index="muestra", columns="serie_modelo", values="comparable").loc[meta.index]
    d = traza.drop_duplicates("serie_modelo").set_index("serie_modelo").loc[x.columns]
    tipo, etiqueta = d.tipo.copy(), d.etiqueta.copy()
    original = x.copy()
    for col in ("dry_cell_weight_g_per_L", "dilution_rate_h_inv"):
        x[col] = meta[col]
        tipo[col], etiqueta[col] = "experimental", col
    log = tipo.isin(["intracellular", "extracellular", "proteina", "ARNm"])
    cols = tipo.index[log]
    x[cols] = np.log(x[cols].where(x[cols] > 0))
    return x, tipo, etiqueta, meta, original


def estandarizar(x, ids):
    from sklearn.preprocessing import StandardScaler

    utiles = x.loc[ids].nunique().gt(1)
    cols = utiles.index[utiles]
    sc = StandardScaler().fit(x.loc[ids, cols])
    z = pd.DataFrame(np.nan, index=x.index, columns=x.columns)
    z[cols] = sc.transform(x[cols])
    return z, pd.Series(sc.mean_, index=cols), pd.Series(sc.scale_, index=cols)


def rho_y_pares(z):
    # pandas calcula los rangos de nuevo en la intersección observada de cada par.
    ok = z.notna().to_numpy(dtype=np.int16)
    return z.corr(method="spearman", min_periods=3), ok.T @ ok


def mapa(destino, x, tipo, meta):
    import matplotlib.pyplot as plt

    z, _, _ = estandarizar(x, x.index)
    rho, _ = rho_y_pares(z)
    # El soporte también se documenta para variables constantes, aunque rho sea indefinido.
    fuente = {}
    for nombre, ids in meta.groupby("dataset_id").groups.items():
        ok = x.loc[ids].notna().to_numpy(dtype=np.int16)
        fuente[nombre] = ok.T @ ok
    n = sum(fuente.values())
    i, j = np.triu_indices(len(tipo), 1)
    r = rho.to_numpy()[i, j]
    k = n[i, j]
    with np.errstate(divide="ignore", invalid="ignore"):
        p = 2 * student.sf(abs(r) * np.sqrt((k-2)/((1-r)*(1+r))), k-2)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    q[ok] = false_discovery_control(p[ok], method="bh")
    def simetrica(v):
        a = np.full(rho.shape, np.nan)
        a[i, j] = a[j, i] = v
        return a
    np.savez_compressed(destino/"spearman.npz", series=tipo.index.to_numpy(str),
                        rho=rho.to_numpy(), p=simetrica(p), q=simetrica(q), n=n,
                        n_ishii=fuente["ISHII2007"], n_gerosa=fuente["MMC2"])
    # Un registro por objetivo y atributo; se conservan también las asociaciones indefinidas.
    objetivos = np.flatnonzero(tipo.eq("intracellular"))
    a, b = np.repeat(objetivos, len(tipo)), np.tile(np.arange(len(tipo)), len(objetivos))
    keep = a != b
    a, b = a[keep], b[keep]
    v = rho.to_numpy()[a,b]
    pd.DataFrame(dict(objetivo=tipo.index[a], atributo=tipo.index[b], tipo=tipo.to_numpy()[b],
                      rho=v, magnitud=abs(v), signo=np.sign(v), p=simetrica(p)[a,b],
                      q=simetrica(q)[a,b], n=n[a,b], n_ishii=fuente["ISHII2007"][a,b],
                      n_gerosa=fuente["MMC2"][a,b])).to_csv(destino/"atributos.csv.gz",index=False)
    comunes = [c for c in z if c.startswith("comun:")]
    fig, axes = plt.subplots(1, 2, figsize=(13, 6), layout="constrained")
    for ax, vals, title, cmap, lim in [(axes[0], rho.loc[comunes, comunes], "Spearman", "coolwarm", (-1,1)),
            (axes[1], pd.DataFrame(n,index=z.columns,columns=z.columns).loc[comunes,comunes], "Cultivos o condiciones con ambas medidas", "viridis", (0,len(z)))]:
        im=ax.imshow(vals,cmap=cmap,vmin=lim[0],vmax=lim[1]); ax.set_title(title)
        labels=[c.split(":")[1] for c in comunes]
        ax.set_xticks(range(len(labels)), labels, rotation=90, fontsize=8)
        ax.set_yticks(range(len(labels)), labels, fontsize=8); fig.colorbar(im,ax=ax,shrink=.65)
    fig.savefig(destino/"spearman.png",dpi=140); plt.close(fig)
