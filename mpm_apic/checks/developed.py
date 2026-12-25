"""Mide fuerzas, espesor y presión a lo largo del corte. Usa N/mm, µm, GPa, K y s."""

from pathlib import Path
import argparse
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from compara import write, read
from campos import bands
from pressure import local
from transient import trace


def readframe(path):
    with path.open() as file:
        keys = file.readline().strip().split(",")
    return np.loadtxt(path, delimiter=",", skiprows=1, dtype=[(k, "f8") for k in keys])


def section(p, dp):
    # Medir el ancho perpendicular al tramo entre dos alturas, sin usar el volumen J.
    x, y = p["x"], p["y"]
    if np.max(y) < 850 + dp:
        return None
    spans = []
    for h in (675, 725, 775, 825):
        a = (y >= h - 40) & (y < h)
        b = (y >= h) & (y < h + 40)
        if min(a.sum(), b.sum()) < 4:
            return None
        center = 0.5 * (x[b].mean() + x[a].mean())
        slope = (x[b].mean() - x[a].mean()) / (y[b].mean() - y[a].mean())
        c = 1 / np.hypot(1, slope)
        t = c * ((x - center) * slope + y - h)
        v = c * (x - center - slope * (y - h))
        use = (abs(t) < dp) & (y > 600)
        if use.sum() < 5:
            return None
        spans.append(np.ptp(v[use]) + dp)
    return np.mean(spans)


def analyze(d, out):
    a = (d / "inputs").read_text().split()
    h, ratio, S, mu, cfl, off, mix, phase, space, end, V, R, rake = map(float, a[:13])
    assert S == 1 and mix == 0 and space == 10 and V == 30
    length = float(a[18]) if len(a) > 18 else 1500.0
    dp = h / ratio
    frames = read(d / "frames.csv")
    hist = read(d / "history.csv")
    assert frames["u"][0] == 0 and abs(frames[-1]["u"] - end) < 1e-7
    assert np.allclose(np.diff(frames["u"]), 10.0)
    assert np.all(np.diff(hist["t"]) > 0) and np.all(np.diff(hist["step"]) > 0)
    assert np.max(hist["errV"]) <= 1.000000001e-9 and min(hist["minGap"]) >= -1.0e-6
    rows = []
    stage = np.full(round(length * 600 / dp**2), 0, dtype=int)
    # Cada punto representa un cuadrado de lado dp en µm y un ancho de 1 mm. Masa en mg.
    mass = dp**2 * 1.0e-15 * 7870 * 1e6
    above = None
    for f in frames:
        u = f["u"]
        p = readframe(d / ("s%04d.csv" % f["frame"]))
        if above is None:
            above = p["y"] >= 700
            labels = np.stack([p["X"], p["Y"]])
            alpha = p["alpha"]
        assert np.array_equal(labels, np.stack([p["X"], p["Y"]]))
        assert np.all(alpha <= p["alpha"]) and len(stage) == len(p)
        alpha = p["alpha"]
        stage[(stage == 0) & (p["y"] >= 650)] = 1
        stage[(stage == 1) & (p["y"] >= 700)] = 2
        high = p["y"] >= 700
        near = (abs(p["x"] - u) < 150) & (abs(p["y"] - 550) < 100)
        z = p["p"][near] * 1e-3
        q = local(f, p, R, rake, dp) if len(z) >= 4 and u > 0 else {}
        xy = np.column_stack((p["x"], p["y"]))
        # La cercanía permite detectar grupos separados, pero no demuestra fractura.
        tree = cKDTree(xy)
        _, cluster = connected_components(
            tree.sparse_distance_matrix(tree, 2.5 * dp, output_type="coo_matrix"), directed=False
        )
        fresh = high & (~above) & (p["X"] >= 100) & (p["Y"] > 500)
        ytop = p["y"].max()
        tip = p["x"][p["y"] > ytop - 25]
        rows.append(
            dict(
                case=d.name,
                u_um=u,
                area_um=bands(p, dp, 50, 250),
                span_um=section(p, dp),
                height_um=ytop - 600,
                top_x_um=np.mean(tip),
                chips=high.sum(),
                new_interior=fresh.sum(),
                retained=((stage == 2) & high).sum(),
                mass_mg=len(p) * mass,
                contact=int(p["contact"].sum()),
                maxT=p["T"].max(),
                outside=len(p) - np.bincount(cluster).max(),
                near=len(z),
                jump2=q.get("p_jump2", 0),
                opposed=q.get("p_opposed", 0),
                pairs=q.get("pairs", 0),
                front_gt5=int(np.sum(abs(z) > 5)),
                front_peak=max(abs(z), default=0),
            )
        )
        above = high
    write(out / (d.name + "_frames.csv"), rows)
    t = hist["t"]
    dt = np.diff(t, prepend=0.0)
    result = []
    for k in range(10, len(frames), 10):
        u = round(rows[k]["u_um"])
        p0, p1 = rows[k - 10], rows[k]
        win = rows[k - 10 : k + 1]
        mask = (hist["u"] > u - 100 + 1e-6) & (hist["u"] <= u + 1e-6)
        r = hist[mask]
        w = dt[mask]
        assert abs(w.sum() - 2e-4) < 1.0e-12

        def value(key):
            v = [x[key] for x in win]
            return np.mean(v) if None not in v else None

        def total(key):
            return sum(x[key] for x in win[1:])

        def avg(key):
            return np.average(r[key], weights=w)

        j = r[-1]
        prev = hist[hist["u"] <= u - 100 + 1e-6]

        def diff(key):
            return j[key] - (prev[key][-1] if len(prev) else 0.0)

        assert abs(avg("Fx") * 1.0e-4 - diff("W")) < 1.0e-9
        result.append(
            dict(
                case=d.name,
                length_um=length,
                u_um=u,
                margin_um=length - u,
                Fc=avg("Fx"),
                Ff=-avg("Fy"),
                area_um=value("area_um"),
                span_um=value("span_um"),
                height_um=p1["height_um"],
                top_x_um=p1["top_x_um"],
                net_pct=(p1["chips"] - p0["chips"]) * dp * dp / 100.0,
                new_interior=total("new_interior"),
                retained=p1["retained"],
                contacts=value("contact"),
                outside=max(x["outside"] for x in win),
                peak_running_GPa=j["pHighAll"] / 1000,
                low_running_GPa=j["pLowAll"] / 1000,
                peak_sample_GPa=r["pmax"].max() / 1000,
                low_sample_GPa=r["pmin"].min() / 1000,
                jump_GPa=np.sqrt(total("jump2") / total("pairs")) if total("pairs") else None,
                opposed_pct=100 * total("opposed") / total("pairs") if total("pairs") else None,
                gt5_pct=100 * total("front_gt5") / total("near") if total("near") else None,
                raw_running_GPa=j["rawHigh"] / 1000,
                energy_pct=100 * j["defect"] / j["W"],
                interval_pct=100 * diff("defect") / diff("W") if abs(diff("W")) > 1.0e-7 else None,
                work_J=diff("W"),
                maxT_K=r["maxT"].max(),
                maxV=r["peakV"].max(),
                minGap_um=r["minGap"].min(),
                residual=r["errV"].max(),
            )
        )
    write(out / (d.name + "_windows.csv"), result)
    if (d / "trace.csv").exists():
        data = list(trace(d))
        if data:
            write(out / (d.name + "_trace.csv"), data)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for d in args.runs:
        analyze(d, args.out)
