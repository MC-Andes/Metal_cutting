"""Perfiles de procedencia y prueba de conexión geométrica con umbral variable."""

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import matplotlib.pyplot as plt


def conectividad(c, k, w, z):
    ids = np.where((z >= -c.h) & (z <= 1.5 * c.d + c.h) & (w >= -0.25 * c.d) & (w <= 3 * c.d))[0]
    if not ids.size:
        return [np.nan] * 3
    starts = z[ids] < 0
    ends = z[ids] >= 1.5 * c.d
    if not np.any(ends):
        return [np.nan] * 3
    tree = cKDTree(np.column_stack([c.x[k, ids], c.y[k, ids]]))
    portions = []
    for factor in (1.25, 1.5, 2.0):
        i, j = tree.query_pairs(c.h * factor, output_type="ndarray").T
        A = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(ids), len(ids)))
        _, tags = connected_components(A, directed=False)
        grounded = np.unique(tags[starts])
        portions.append(np.mean(np.isin(tags[ends], grounded)))
    return portions


def perfiles(c, dst, save, tool):
    z = c.z
    w = c.w
    top = np.flatnonzero(c.Y == c.Y.max())
    top = top[np.argsort(c.X[top])]
    d = c.d
    rows = []
    indices = []
    for k, u in enumerate(c.u):
        side = top[np.argmax(z[k, top]) :]
        ids = side[(z[k, side] >= 0.5 * d) & (z[k, side] <= 1.5 * d)]
        indices.append(ids)
        ok = len(ids) >= 4 and np.ptp(z[k, ids]) >= d - 2 * c.h
        vals = [np.nan] * 5
        if ok:
            zz = z[k, ids] - d
            x = c.x[k, ids] - u
            slope, c0 = np.polyfit(zz, x, 1)
            angle = -np.degrees(np.arctan(slope))
            width = (c0 - c.xcara(d)) * np.cos(c.a)
            resid = np.sqrt(np.mean((x - slope * zz - c0) ** 2))
            vals = [angle, width, resid, np.ptp(w[k, ids]), np.median(c.X[ids])]
        conn = conectividad(c, k, w[k], z[k])
        rows.append(
            dict(
                k=k,
                u_um=u,
                marcadores=len(ids),
                z_cubierta_um=np.ptp(z[k, ids]) if len(ids) else 0.0,
                inclinacion_desde_vertical_grados=vals[0],
                ancho_normal_en_d_um=vals[1],
                residuo_rms_x_um=vals[2],
                rango_w_um=vals[3],
                X_mediana_um=vals[4],
                fraccion_conectada_125=conn[0],
                fraccion_conectada_150=conn[1],
                fraccion_conectada_200=conn[2],
            )
        )
    save(dst / "frente.csv", rows)
    return rows, indices


def compara(cases, output, tool):
    """cases es una lista de ternas (nombre, caso, lista de índices por instante)."""
    fig, axes = plt.subplots(
        2, len(cases), squeeze=False, figsize=(5.1 * len(cases) + 0.8, 9.5), layout="constrained"
    )
    high = max(np.max(c.z[-1]) for _, c, _ in cases) + 20
    for j, (name, c, ids) in enumerate(cases):
        ax = axes[0, j]
        bounds = (-130, 315)
        ax.add_patch(plt.Polygon(tool(c), facecolor="#cedbe1", edgecolor="#354e5f", zorder=1))
        body = c.Y < c.Y.max()
        z = c.z
        w = c.w
        xi = c.xi
        d = c.d
        ax.scatter(xi[-1, body], z[-1, body], s=6, c="#97acb5", edgecolor="none")
        ax.scatter(xi[-1, ~body], z[-1, ~body], s=13, c="#007d78", edgecolor="none")
        for q in [0.5, 1.0, 1.5]:
            ax.plot([c.xcara(d * q), bounds[1]], [d * q] * 2, ls="--", lw=0.65, c="#506980")
        ax.scatter(xi[-1, ids[-1]], z[-1, ids[-1]], s=17, c="#c3542b", edgecolor="none")
        ax.set(aspect="equal", xlim=bounds, ylim=(-150, high), xlabel="x − avance  (µm)")
        if not j:
            ax.set_ylabel("y − H  (µm)")
        ax.set_title(f"{name}   /   {c.u[-1]:.0f} µm de avance", loc="left")
        ax = axes[1, j]
        ax.axhspan(0.5 * d, 1.5 * d, color="#e9f4f3", zorder=0.1)
        ctop = np.flatnonzero(~body)
        ctop = ctop[np.argsort(c.X[ctop])]
        for lag, col in [(2 * d, "#9daeb7"), (d, "#4679a0"), (0, "#b34b2e")]:
            k = np.argmin(abs(c.u - c.u[-1] + lag))
            choice = ctop[np.argmax(z[k, ctop]) :]
            ax.scatter(w[k, choice], z[k, choice], s=14, c=col, label=f"{c.u[k]:.0f} µm")
        ax.set(xlim=(0, 300), ylim=(0, high), xlabel="Distancia horizontal a la cara de ataque  (µm)")
        if not j:
            ax.set_ylabel("y − H  (µm)")
        ax.legend(loc="upper right", fontsize=8, frameon=False)
        ax.grid(alpha=0.15)
    fig.suptitle(
        "Borde exterior   /   Fila superior inicial en verde, tramo analizado en naranja",
        fontweight="bold",
        fontsize=13,
    )
    fig.savefig(output, dpi=165)
    plt.close(fig)
