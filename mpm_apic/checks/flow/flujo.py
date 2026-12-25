"""Diagnóstico de transporte de masa en MPM con puntos materiales persistentes.

python -B flujo.py directorio_de_la_corrida [--salida destino]
Todos los límites geométricos se miden en µm. El peso másico es físico,
independiente de cualquier escalado inercial en el integrador.
"""

from pathlib import Path
import argparse, csv, json
from dataclasses import dataclass
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon


@dataclass
class Caso:
    u: np.ndarray
    t: np.ndarray
    X: np.ndarray
    Y: np.ndarray
    x: np.ndarray
    y: np.ndarray
    h: float
    H: float = 600.0
    d: float = 100.0
    R: float = 25.0
    rake: float = 10.0
    clearance: float = 7.0

    @property
    def m(self):
        return 7870 * 1e-3 * 1e-12 * self.h**2  # kg por punto, ancho 1 mm

    @property
    def a(self):
        return np.radians(self.rake)

    @property
    def b(self):
        return np.radians(self.clearance)

    @property
    def z(self):
        return self.y - self.H

    @property
    def yf(self):
        return self.H - self.d

    @property
    def yr(self):
        return self.yf + self.R * (1 + np.sin(self.a))

    @property
    def xr(self):
        return self.R * (np.cos(self.a) - 1)

    @property
    def xi(self):
        return self.x - self.u[:, None]

    @property
    def w(self):
        return self.xi - self.xcara(self.z)

    @property
    def s(self):
        return (self.y - self.yr) * np.cos(self.a) - (self.xi - self.xr) * np.sin(self.a)

    @property
    def early(self):
        return self.X < self.d

    def xcara(self, z):
        return self.xr - (z + self.H - self.yr) * np.tan(self.a)

    def barrido(self, i, j):
        return self.d * (self.u[j] - self.u[i]) / self.h**2


def carga(path, H=600.0, d=100.0, R=25.0, rake=10.0, clearance=7.0):
    meta = np.atleast_1d(np.genfromtxt(path / "frames.csv", delimiter=",", names=True))
    assert len(meta) > 1 and np.all(np.diff(meta["t"]) > 0) and np.all(np.diff(meta["u"]) > 0)
    assert abs(meta["u"][0]) < 1e-5, "Se requiere la muestra inicial"
    x, y = [], []
    for k, n in enumerate(meta["frame"]):
        f = path / f"s{int(n):04d}.csv"
        with f.open() as fi:
            cols = next(csv.reader(fi))
        X, Y, xt, yt = np.loadtxt(
            f,
            delimiter=",",
            skiprows=1,
            usecols=[cols.index(key) for key in ("X", "Y", "x", "y")],
            unpack=True,
        )
        if k == 0:
            X0, Y0 = X, Y
            xs = np.unique(X)
            ys = np.unique(Y)
            h = H / len(ys)
            assert (
                len(xs) * len(ys) == X.size
                and np.unique(np.stack([X, Y], axis=1), axis=0).shape[0] == X.size
            )
            for seq in (xs, ys):
                assert np.allclose(seq, (0.5 + np.arange(len(seq))) * h, rtol=1e-6, atol=1e-5), (
                    "Se espera una retícula centrada"
                )
            assert np.allclose(X, xt, atol=1e-6) and np.allclose(Y, yt, atol=1e-6)
        assert np.array_equal(X0, X) and np.array_equal(Y0, Y), (
            "Cambio de identidad o pérdida de partículas"
        )
        assert np.all(np.isfinite(xt)) and np.all(np.isfinite(yt))
        x.append(xt)
        y.append(yt)
    return Caso(meta["u"], meta["t"], X0, Y0, np.array(x), np.array(y), h, H, d, R, rake, clearance)


def escribe(p, rows, fields=None):
    with p.open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields if fields else list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


def cruces(a, b, level):
    """Cruces firmados a=level. Los cálculos usan segmentos entre muestras."""
    upper = a >= level
    k, i = np.nonzero(upper[1:] != upper[:-1])
    f = (level - a[k, i]) / (a[k + 1, i] - a[k, i])
    b_hit = b[k, i] + f * (b[k + 1, i] - b[k, i])
    sign = np.where(upper[k + 1, i], 1, -1)
    return k, i, f, b_hit, sign


def bins(idx, val, n):
    return np.bincount(idx, weights=val, minlength=n - 1).astype(int)


def proximo(x):
    return np.median(x) if x.size else np.nan


def balance(c, ancho=2.0):
    n = len(c.u)
    d = c.d
    w, z = c.w, c.z
    lo, hi = -d / 4, d * ancho
    ejes = np.array([0.0, 0.5, 1.0, 1.5]) * d
    vertical = []
    libre = []
    events = []
    for jj, H in enumerate(ejes):
        k, i, f, a, dir = cruces(z, w, H)
        good = (a >= lo) & (a < hi)
        vertical.append(bins(k, dir * good, n))
        libre.append(bins(k, dir, n))
        for a1, b1, t1, s1, p1, ok in zip(k, i, f, a, dir, good):
            events.append(
                dict(
                    k=int(a1 + 1),
                    punto=int(b1),
                    avance_um=float(c.u[a1] + t1 * (c.u[a1 + 1] - c.u[a1])),
                    z_um=H,
                    signo=int(p1),
                    w_um=s1,
                    dentro=int(ok),
                    X_um=c.X[b1],
                    Y_um=c.Y[b1],
                )
            )
    # Registro explícito de las dos caras laterales. El peso de ambas se suma
    # como flujo entrante. Se contrasta con el cambio independiente de población.
    k0, _, _, z0, s0 = cruces(w, z, lo)
    k1, _, _, z1, s1 = cruces(w, z, hi)
    history = []
    for j in range(1, len(ejes)):
        ze = ejes[j]
        lateral = bins(k0, s0 * ((z0 >= 0) & (z0 < ze)), n) - bins(k1, s1 * ((z1 >= 0) & (z1 < ze)), n)
        M = np.sum((z >= 0) & (z < ze) & (w >= lo) & (w < hi), axis=1)
        resid = np.diff(M) - vertical[0] - lateral + vertical[j]
        if np.max(abs(resid)) > 0:
            raise ValueError("El balance de la banda no cerró. Revisar cruces de esquinas", j, resid)
        for i in range(1, n):
            history.append(
                dict(
                    k=i,
                    u_um=c.u[i],
                    altura_um=ze,
                    entrada_base=vertical[0][i - 1],
                    entrada_lateral=lateral[i - 1],
                    salida=vertical[j][i - 1],
                    delta_n=M[i] - M[i - 1],
                    n_en_banda=M[i],
                    residuo=resid[i - 1],
                )
            )
    assert np.array_equal(np.array(libre), np.array([np.diff(np.sum(z >= H, axis=1)) for H in ejes]))
    return np.array(vertical), np.array(libre), events, history


def ventanas(c):
    """Ventanas de longitud nominal 1 d y origen cada medio d. Incluye la final."""
    u = c.u
    rows = {(max(0, np.argmin(abs(u - u[-1] + c.d))), len(u) - 1)}
    if u[-1] <= c.d:
        rows = {(0, len(u) - 1)}
    for end in np.arange(c.d, u[-1] + 1e-5, c.d / 2):
        rows.add((np.argmin(abs(u - end + c.d)), np.argmin(abs(u - end))))
    return sorted((int(i), int(j)) for i, j in rows if i < j)


def tabla_ventanas(c, vertical, libre, events, history):
    table = []
    for i, j in ventanas(c):
        N = c.barrido(i, j)
        for n, H in enumerate([0.0, 0.5 * c.d, c.d, 1.5 * c.d]):
            es = [ev for ev in events if i < ev["k"] <= j and ev["z_um"] == H and ev["dentro"]]
            up = [e for e in es if e["signo"] == 1]
            ps = np.unique([e["punto"] for e in up]).astype(int)
            Q = vertical[n, i:j].sum()
            bal = [ev for ev in history if i < ev["k"] <= j and ev["altura_um"] == H]
            entry = sum(ev["entrada_lateral"] for ev in bal) / N if bal else np.nan
            storage = sum(ev["delta_n"] for ev in bal) / N if bal else np.nan
            table.append(
                dict(
                    desde_um=c.u[i],
                    hasta_um=c.u[j],
                    z_um=H,
                    base_rel=vertical[0, i:j].sum() / N,
                    laterales_rel=entry,
                    almacen_rel=storage,
                    salida_rel=Q / N,
                    salida_ancholibre_rel=libre[n, i:j].sum() / N,
                    salida_mg_s=Q * c.m * 1e6 / (c.t[j] - c.t[i]),
                    pasos_arriba=len(up),
                    pasos_abajo=len(es) - len(up),
                    ids_suben=len(ps),
                    X_mediana_um=proximo(c.X[ps]),
                    origen_borde=np.mean(c.early[ps]) if ps.size else np.nan,
                    origen_bajo_corte=np.mean(c.Y[ps] < c.yf) if ps.size else np.nan,
                )
            )
    return table


def secuencias(c, events):
    """Primer paso por ambas secciones de una misma partícula sin retornar bajo la primera."""
    pending = {}
    reached = {}
    paths = []
    last_z = c.z[-1]
    for e in sorted(events, key=lambda e: e["avance_um"]):
        p = e["punto"]
        H = e["z_um"]
        u = e["avance_um"]
        if H == c.d / 2:
            if e["signo"] == 1 and e["dentro"]:
                pending[p] = u
            else:
                pending.pop(p, None)
        if H == c.d and e["signo"] == 1 and e["dentro"] and p in pending and p not in reached:
            reached[p] = u
            paths.append(
                dict(
                    punto=p,
                    X_um=c.X[p],
                    Y_um=c.Y[p],
                    avance_05d_um=pending[p],
                    avance_d_um=u,
                    delta_avance_um=u - pending[p],
                    z_final_um=last_z[p],
                    alcanza_fin=int(last_z[p] >= c.d),
                )
            )
    return paths


def rake_track(c):
    # Partículas que en ambos extremos de un intervalo están dentro de una
    # distancia normal de 1.5 pasos de partícula y por encima de la tangencia.
    g = c.w * np.cos(c.a)
    s = c.s
    inside = (g >= -0.1 * c.h) & (g < 1.5 * c.h) & (s >= 0)
    r = []
    bouts = []
    first = {}
    n = len(c.u)
    for k in range(n):
        ids = set(np.where(inside[k])[0])
        for i in list(first):
            if i not in ids:
                a = first.pop(i)
                bouts.append((i, a, k - 1))
        for i in ids:
            if i not in first:
                first[i] = k
        if k > 0:
            valid = inside[k] & inside[k - 1]
            du = c.u[k] - c.u[k - 1]
            vt = (s[k] - s[k - 1])[valid] / du
            r.append(
                dict(
                    k=k,
                    u_um=c.u[k],
                    n_cerca=len(ids),
                    n_siguen=valid.sum(),
                    ds_du_mediana=proximo(vt),
                    ds_du_p90=np.percentile(vt, 90) if vt.size else np.nan,
                    ds_du_max=np.max(vt) if vt.size else np.nan,
                    X_mediana_um=proximo(c.X[valid]),
                )
            )
    bouts.extend((i, a, n - 1) for i, a in first.items())
    b = [
        dict(
            punto=i,
            X_um=c.X[i],
            Y_um=c.Y[i],
            inicio_um=c.u[a],
            fin_um=c.u[z],
            n_muestras=z - a + 1,
            recorrido_s_um=s[z, i] - s[a, i],
            duracion_s=c.t[z] - c.t[a],
        )
        for i, a, z in bouts
    ]
    return r, b


def estela(c):
    # Distancia horizontal positiva hacia atrás del punto inferior. Bines de ancho 2h.
    d = c.d
    h = c.h
    step = 2 * h
    distance = -c.R - c.xi
    yf = c.yf
    dy_ref = c.R * (1 - np.cos(c.b))
    yface = yf + dy_ref + np.tan(c.b) * (distance - c.R * np.sin(c.b))
    behind = (distance > c.R * np.sin(c.b)) & (c.y <= yface + h * 0.5)
    rows = []
    for k, u in enumerate(c.u):
        for r in np.arange(step / 2, 2 * d, step):
            pick = np.flatnonzero(behind[k] & (distance[k] >= r - step / 2) & (distance[k] < r + step / 2))
            if not pick.size:
                continue
            p = pick[np.argmax(c.y[k, pick])]
            rows.append(
                dict(
                    k=k,
                    u_um=u,
                    r_um=r,
                    ymax_um=c.y[k, p],
                    y_cor_um=c.y[k, p] + 0.5 * h,
                    punto=p,
                    X_um=c.X[p],
                    Y_um=c.Y[p],
                    n=len(pick),
                )
            )
    return rows


def cortes(c):
    # Sección horizontal. Ancho de la nube, sin decidir a priori continuidad.
    rows = []
    d = c.d
    h = c.h
    z = c.z
    w = c.w
    for k, u in enumerate(c.u):
        for H in np.arange(h, 2.5 * d, h):
            sel = (z[k] >= H - h) & (z[k] < H + h) & (w[k] >= -0.25 * d) & (w[k] < 2 * d)
            ids = np.where(sel)[0]
            if not ids.size:
                continue
            x = np.sort(w[k, ids])
            rows.append(
                dict(
                    k=k,
                    u_um=u,
                    z_um=H,
                    n=len(ids),
                    wmin_um=x[0],
                    wmax_um=x[-1],
                    amplitud_um=np.ptp(x),
                    mayor_hueco_centros_um=np.max(np.diff(x), initial=0.0),
                    origen_borde=np.mean(c.early[ids]),
                )
            )
    return rows


def tool(c):
    up = 8 * c.d
    A = np.linspace(c.a, -np.pi / 2 - c.b, 101)
    X = -c.R + c.R * np.cos(A)
    Y = c.R - c.d + c.R * np.sin(A)
    left = -8 * c.d
    return np.array(
        [[c.xcara(up), up], *zip(X, Y), [left, Y[-1] + (X[-1] - left) * np.tan(c.b)], [left, up]]
    )


def figure(c, vert, free, wake, table, paths, stage, out, name):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#92a6b2",
            "axes.labelcolor": "#233f54",
            "axes.titlecolor": "#143248",
            "text.color": "#19384a",
            "xtick.color": "#344e60",
            "ytick.color": "#344e60",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.6), layout="constrained")
    d = c.d
    h = c.h
    u = c.u
    fig.suptitle(
        f"Flujo en el marco de la herramienta    /    {name}    ·    avance {u[-1]:.1f} µm",
        fontsize=16,
        fontweight="bold",
    )
    left = -max(2.5 * d, min(4 * d, u[-1]))
    right = 3 * d
    low = -1.8 * d
    high = max(1.65 * d, c.z[-1].max() + h * 2)
    for ax in axes[0]:
        ax.add_patch(Polygon(tool(c), facecolor="#c4cfd6", edgecolor="#455e71", lw=0.9, zorder=1))
        ax.set(
            xlim=(left, right),
            ylim=(low, high),
            aspect="equal",
            xlabel="x − avance  (µm)",
            ylabel="y − H  (µm)",
        )
        for v in (0.0, 0.5 * d, d):
            ax.plot([c.xcara(v), c.xcara(v) + 2 * d], [v, v], color="#4b5e69", lw=0.75, ls="--", zorder=1)
        ax.axhline(-d, zorder=1.5, color="#587888", ls=":", lw=0.9)
    ax = axes[0, 0]
    ax.set_title("Origen inicial de los puntos materiales", loc="left")
    mode = np.where(c.Y < c.yf, 0, np.where(c.X < d, 1, 2))
    markers = max(1.3, min(22.0, (h * 380 / (right - left)) ** 2 * 0.56))
    for j, (col, key) in enumerate(
        [("#93abb8", "Bajo el corte"), ("#ca7749", "Capa, X < d"), ("#007d78", "Capa, X ≥ d")]
    ):
        ids = mode == j
        ax.scatter(c.xi[-1, ids], c.z[-1, ids], s=markers, c=col, label=key, edgecolors="none")
    ax.legend(loc="upper right", ncol=1, markerscale=1.25, frameon=True, framealpha=0.92, fontsize=8)
    ax = axes[0, 1]
    ax.set_title("Posiciones de trazadores cada muestra", loc="left")
    ax.scatter(c.xi[-1], c.z[-1], s=markers * 0.7, c="#c4cfd6", edgecolors="none")
    # Preferir secuencias confirmadas de 0.5d a d. Añadir una traza de estela.
    ids = [p["punto"] for p in paths if p["alcanza_fin"]]
    if len(ids) < 2:
        ids = list(np.flatnonzero(c.z[-1] >= max(0.0, c.z[-1].max() - 0.4 * d)))
    ids = np.unique(ids).astype(int)
    if ids.size:
        ids = ids[np.argsort(c.X[ids])]
        ids = ids[np.unique(np.round(np.linspace(0, len(ids) - 1, min(6, len(ids)))).astype(int))]
    # El color identifica la partícula. No se dibujan segmentos entre posiciones.
    ids = list(ids)
    xi = c.xi
    zz = c.z
    for s in [0.6, 1.4]:
        trial = [r for r in wake if r["k"] == len(c.u) - 1 and abs(r["r_um"] - s * d) <= c.h]
        if trial:
            ids.append(trial[0]["punto"])
    for j, p in enumerate(ids):
        col = plt.cm.tab10(j)
        ax.scatter(xi[:, p], zz[:, p], s=5, color=col, lw=0, zorder=2)
        ax.scatter(xi[-1, p], zz[-1, p], s=21, facecolors="none", edgecolor=col, lw=1.25, zorder=3)
    ax.text(0.025, 0.94, "○  posición final", transform=ax.transAxes, fontsize=9)
    ax = axes[1, 0]
    ax.set_title("Caudal neto / caudal nominal de la capa", loc="left")
    a = [r for r in table if r["z_um"] == 0]
    if len(a) > 1:
        for z, co in zip([0.0, 0.5 * d, d], ["#637886", "#007d78", "#be5e35"]):
            rows = [r for r in table if r["z_um"] == z]
            xx = np.array([r["hasta_um"] for r in rows])
            ax.plot(
                xx,
                [r["salida_rel"] for r in rows],
                color=co,
                marker="o",
                markersize=4,
                lw=1.7,
                label=f"y − H = {z:g} µm",
            )
        ax.set_xlabel("Avance al cierre de cada ventana de ≈ d  (µm)")
    else:
        ax.bar(np.arange(3), [r["salida_rel"] for r in table[:3]], color=["#637886", "#007d78", "#be5e35"])
        ax.set_xticks(np.arange(3), ["0", f"{d / 2:g}", f"{d:g}"])
        ax.set_xlabel(f"y − H  (µm)  ·  media sobre {u[-1]:g} µm de avance")
    if len(a) > 1:
        ax.legend(frameon=False, fontsize=8, loc="best")
    ax.axhline(1, color="#678593", ls=":", lw=1)
    ax.set_ylabel("Caudal normalizado")
    ax.grid(axis="y", alpha=0.17)
    ax = axes[1, 1]
    ax.set_title("Estela detrás del punto inferior", loc="left")
    ax.axhspan(-0.5 * h, 0.5 * h, color="#e3eeee")
    ax.axhline(0, ls=":", color="#4c706e")
    labels = []
    for shift, co in [(d, "#99adba"), (0.5 * d, "#bc6c47"), (0, "#007d78")]:
        k = np.argmin(abs(u - u[-1] + shift))
        rows = [r for r in wake if r["k"] == k]
        if k in labels or not len(rows):
            continue
        labels.append(k)
        ax.plot(
            [r["r_um"] for r in rows],
            [r["y_cor_um"] - c.yf for r in rows],
            color=co,
            lw=1.2,
            marker="o",
            markersize=3,
            label=f"{u[k]:.0f} µm de avance",
        )
    ax.set(xlim=(0, 2 * d), xlabel="Distancia hacia atrás  (µm)", ylabel="Cota estimada − nominal  (µm)")
    if labels:
        ax.legend(frameon=False, loc="best", fontsize=8)
    ax.grid(axis="y", alpha=0.17)
    fig.savefig(out / "Transporte.png", dpi=165)
    plt.close(fig)


def numero(value, nd=2):
    if value is None or not np.isfinite(value):
        return "s/d"
    return f"{value:.{nd}f}".replace(".", ",")


def resultado(c, out, name):
    out.mkdir(exist_ok=True, parents=True)
    from frente import perfiles

    exterior, _ = perfiles(c, out, escribe, tool)
    vert, free, ev, history = balance(c)
    table = tabla_ventanas(c, vert, free, ev, history)
    paths = secuencias(c, ev)
    ra, bouts = rake_track(c)
    est = estela(c)
    sections = cortes(c)
    escribe(
        out / "cruces.csv",
        ev,
        ["k", "punto", "avance_um", "z_um", "signo", "w_um", "dentro", "X_um", "Y_um"],
    )
    escribe(out / "balance.csv", history)
    escribe(out / "ventanas.csv", table)
    escribe(
        out / "paso_doble.csv",
        paths,
        [
            "punto",
            "X_um",
            "Y_um",
            "avance_05d_um",
            "avance_d_um",
            "delta_avance_um",
            "z_final_um",
            "alcanza_fin",
        ],
    )
    escribe(out / "cerca_ataque.csv", ra)
    escribe(
        out / "residencias.csv",
        bouts,
        ["punto", "X_um", "Y_um", "inicio_um", "fin_um", "n_muestras", "recorrido_s_um", "duracion_s"],
    )
    escribe(
        out / "estela.csv", est, ["k", "u_um", "r_um", "ymax_um", "y_cor_um", "punto", "X_um", "Y_um", "n"]
    )
    escribe(
        out / "secciones.csv",
        sections,
        [
            "k",
            "u_um",
            "z_um",
            "n",
            "wmin_um",
            "wmax_um",
            "amplitud_um",
            "mayor_hueco_centros_um",
            "origen_borde",
        ],
    )
    figure(c, vert, free, est, table, paths, ra, out, name)
    i, j = ventanas(c)[-1]
    u = c.u
    d = c.d
    supply = c.barrido(i, j)
    final = table[-4:]
    a = final[2]
    fid = [p for p in paths if p["alcanza_fin"]]
    settled = [p for p in fid if i >= 0 and u[i] < p["avance_d_um"] <= u[j]]
    E = [r for r in est if r["k"] == j and d / 2 <= r["r_um"] <= 2 * d]
    error = np.array([r["y_cor_um"] - c.yf for r in E])
    old = np.array([r["X_um"] < d for r in E], dtype=bool)
    long = [r for r in bouts if r["n_muestras"] > 1]
    maxt = max((r["recorrido_s_um"] for r in long), default=None)
    along = sum(r["recorrido_s_um"] >= d for r in long)
    net = np.sum(c.z[-1] >= d) * c.h**2
    sens = {}
    for L in [1.5, 2.0, 3.0]:
        vv = vert if L == 2.0 else balance(c, L)[0]
        sens[str(L)] = vv[2, i:j].sum() / supply
    nom = supply * c.m * 1e6 / (c.t[j] - c.t[i])
    outdata = dict(
        exterior_grados=exterior[-1]["inclinacion_desde_vertical_grados"],
        ancho_normal_um=exterior[-1]["ancho_normal_en_d_um"],
        conectados_15=exterior[-1]["fraccion_conectada_150"],
        caso=name,
        puntos=len(c.X),
        muestreo=len(c.u),
        avance_um=u[-1],
        desde_um=u[i],
        separacion_um=c.h,
        d_um=c.d,
        H_um=c.H,
        R_um=c.R,
        ataque=c.rake,
        incidencia=c.clearance,
        flujo_nominal_mg_s=nom,
        z_cima_um=c.z[-1].max(),
        area_sobre_d_um2=net,
        fraccion_flujo_base=final[0]["salida_rel"],
        fraccion_flujo_05d=final[1]["salida_rel"],
        fraccion_flujo_d=a["salida_rel"],
        fraccion_flujo_15d=final[3]["salida_rel"],
        sensibilidad_anchura_en_d=sens,
        flujo_d_mg_s=a["salida_mg_s"],
        fraccion_lateral=a["laterales_rel"],
        fraccion_almacen=a["almacen_rel"],
        ids_dobles=len(paths),
        ids_dobles_final=len(fid),
        ids_dobles_final_ultima=len(settled),
        nuevos_x_ge_d=sum(p["X_um"] >= d for p in settled),
        bajo_corte=sum(p["Y_um"] < c.yf for p in settled),
        mediana_du_um=proximo(np.array([p["delta_avance_um"] for p in settled])),
        avance_max_en_ataque_um=maxt,
        episodios_ataque_ge_d=along,
        estela_bines=len(E),
        estela_cota_mediana_um=proximo(error),
        estela_abs_max_um=np.max(abs(error)) if error.size else None,
        estela_borde=old.sum() / len(E) if E else None,
    )
    for key, v in list(outdata.items()):
        if isinstance(v, (np.integer, np.floating, float)):
            outdata[key] = (v.item() if isinstance(v, np.generic) else v) if np.isfinite(v) else None
    (out / "diagnostico.json").write_text(
        json.dumps(outdata, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    )
    md = [
        f"# Transporte relativo a la herramienta · {name}",
        "",
        f"Para {len(c.X)} puntos persistentes con separación inicial {numero(c.h)} µm, se compararon {len(c.u)} instantes. La última ventana abarca {numero(u[i])}–{numero(u[j])} µm de avance. El caudal másico nominal físico en ella es {numero(nom)} mg/s.",
        "",
        "![Transporte relativo](Transporte.png)",
        "",
        "| Altura sobre H, µm | Cruces ↑ / ↓ | Caudal, mg/s | Caudal / nominal | Ancho sin limitar / nominal | X inicial mediana, µm |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in final:
        md.append(
            f"| {numero(r['z_um'], 0)} | {r['pasos_arriba']} / {r['pasos_abajo']} | {numero(r['salida_mg_s'])} | {numero(r['salida_rel'], 3)} | {numero(r['salida_ancholibre_rel'], 3)} | {numero(r['X_mediana_um'], 1)} |"
        )
    md += [
        "",
        f"En la banda de 0 a d de altura, la entrada inferior normalizada fue {numero(a['base_rel'], 3)}, el aporte lateral neto {numero(a['laterales_rel'], 3)}, la variación almacenada {numero(a['almacen_rel'], 3)} y la salida {numero(a['salida_rel'], 3)}. El residuo de conteo fue cero en todas las muestras. Al mover el límite exterior de 1,5d a 3d la salida normalizada cambia de {numero(sens['1.5'], 3)} a {numero(sens['3.0'], 3)}.",
        "",
        f"En toda la trayectoria, {len(paths)} partículas cruzaron en orden d/2 y d sobre la cara, y {len(fid)} acabaron aún sobre d. Entre ellas, {len(settled)} cruzaron d durante la última ventana. De estas últimas, {outdata['nuevos_x_ge_d']} iniciaron a X ≥ d y {outdata['bajo_corte']} bajo la cota de corte. La mediana del avance para recorrer ambas secciones fue {numero(outdata['mediana_du_um'])} µm. Se identificaron {along} episodios cerca del ataque con avance tangencial neto ≥ d. El mayor desplazamiento tangencial entre episodios con dos muestras o más fue {numero(maxt)} µm.",
        "",
        f"En la estela entre 0,5d y 2d detrás del punto inferior hay {len(E)} bines ocupados. El sesgo mediano de la cota estimada es {numero(outdata['estela_cota_mediana_um'])} µm y el máximo valor absoluto es {numero(outdata['estela_abs_max_um'])} µm. La fracción de bines cuyo punto superior procede de X < d es {numero(outdata['estela_borde'], 3)}. El estimador usa el centro más alto más media separación inicial.",
        "",
        f"Los marcadores de la fila superior inicial en la rama exterior entre H + 0,5d y H + 1,5d se aproximan por una recta inclinada {numero(outdata['exterior_grados'], 1)}° respecto de la vertical. Su distancia normal al ataque a la altura H + d es {numero(outdata['ancho_normal_um'], 1)} µm. La fracción conectada con la entrada por vecinos separados a lo sumo 1,5h es {numero(outdata['conectados_15'], 2)}. El grafo evalúa la ocupación de la nube a escala de partículas.",
        "",
        "Las posiciones de las figuras son muestras directas. Las rectas entre muestras se usan únicamente para el conteo de cruces en la banda móvil. Las limitaciones del estimador y las definiciones de las secciones se indican en [el método](../Metodo.md). La abreviatura s/d indica que faltan datos para esa medición.",
    ]
    (out / "Lectura.md").write_text("\n".join(md) + "\n")
    print(json.dumps(outdata, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directorio", type=Path)
    ap.add_argument("--salida", type=Path)
    ap.add_argument("--nombre", type=str)
    for key, defa in [("H", 600.0), ("d", 100.0), ("R", 25.0), ("rake", 10.0), ("clearance", 7.0)]:
        ap.add_argument("--" + key, type=float, default=defa)
    args = ap.parse_args()
    dst = args.salida or Path(__file__).resolve().parent / args.directorio.name
    resultado(
        carga(args.directorio, args.H, args.d, args.R, args.rake, args.clearance),
        dst,
        args.nombre or args.directorio.name,
    )
