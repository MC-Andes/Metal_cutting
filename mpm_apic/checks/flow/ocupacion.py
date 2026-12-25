"""Comprobaciones de ocupación física en H + [0,5d,1,5d]."""

from flujo import Path, np, carga, escribe, argparse, ventanas, tool
from frente import perfiles
from scipy.spatial import cKDTree


def chequeo(c, folder, dst):
    front, _ = perfiles(c, dst, escribe, tool)
    fs = np.atleast_1d(np.genfromtxt(folder / "frames.csv", delimiter=",", names=True))
    i, j = ventanas(c)[-1]
    w = c.w
    z = c.z
    h = c.h
    d = c.d
    reports = []
    for k in range(i, j + 1):
        file = folder / f"s{int(fs[k]['frame']):04d}.csv"
        names = file.open().readline().strip().split(",")
        vy, J = np.loadtxt(
            file, delimiter=",", skiprows=1, usecols=[names.index(key) for key in ("vy", "J")], unpack=True
        )
        G = front[k]["ancho_normal_en_d_um"]
        angle = front[k]["inclinacion_desde_vertical_grados"]
        if not np.isfinite(G):
            continue
        # Estas cifras son medidas integrales por intervalo de altura d, sin
        # suponer que existe una sección de viruta constante.
        test = (w[k] >= -d / 4) & (w[k] < 3 * d) & (z[k] >= 0.5 * d) & (z[k] < 1.5 * d)
        width = J[test].sum() * h * h * np.cos(c.a) / d
        U = (c.u[j] - c.u[i]) * 1e-6 / (c.t[j] - c.t[i])
        vv = vy[test].mean() / U
        qv = vy[test].sum() / U * h * h / (d * d)
        # Distancia geométrica al punto más próximo en la parte central.
        zs = np.arange(0.5 * d, 1.5 * d + h / 20, h / 10)
        ws = np.arange(2 * h, 3 * d, h / 10)
        A, B = np.meshgrid(ws, zs)
        dw_dz = np.tan(c.a) - np.tan(np.radians(angle))
        inside = A <= G / np.cos(c.a) + dw_dz * (B - d) - 2 * h
        Q = np.column_stack([A[inside] + c.xcara(B[inside]) + c.u[k], B[inside] + c.H])
        tree = cKDTree(np.column_stack([c.x[k, :], c.y[k, :]]))
        gap = tree.query(Q)[0]
        reports.append(
            dict(
                k=k,
                u_um=c.u[k],
                centros=int(test.sum()),
                ancho_frente_um=G,
                ancho_J_um=width,
                vy_sobre_V=vv,
                caudal_rel_muestra=qv,
                distancia_max_sobre_h=max(gap) / h,
                fraccion_con_distancia_mayor_h=np.mean(gap > h),
            )
        )
    if not reports:
        return
    escribe(dst / "ocupacion.csv", reports)
    print(folder.name, "ultima muestra", reports[-1])
    print(
        "media sencilla de las muestras finales",
        {k: round(float(np.mean([r[k] for r in reports])), 4) for k in reports[-1]},
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("casos", nargs="+", type=Path)
    args = ap.parse_args()
    for path in args.casos:
        pars = (path / "inputs").read_text().split()
        R, rake = map(float, pars[11:13]) if len(pars) > 10 else (25.0, 10.0)
        chequeo(carga(path, R=R, rake=rake), path, Path(__file__).resolve().parent / path.name)
