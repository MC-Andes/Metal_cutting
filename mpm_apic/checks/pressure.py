"""Compara presiones entre vecinos cerca del filo, antes de dibujar la superficie."""

import argparse
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from compara import read, write


def local(f, p, R, rake, spacing):
    # Mantener la misma zona de medida aunque cambie el tamaño de celda.
    x, y = p["x"] - f["u"], p["y"]
    front = (abs(x) < 150) & (abs(y - 550) < 100)
    q = np.column_stack((x[front], y[front]))
    i, j = cKDTree(q).query_pairs(1.5 * spacing, output_type="ndarray").T
    a = np.radians([-97.0, rake])
    r = q - np.array([-R, 500 + R])
    mid = np.mean(a)
    angle = (np.arctan2(r[:, 1], r[:, 0]) - mid + np.pi) % (2 * np.pi) - np.pi + mid
    half = np.arccos(np.clip(R / np.linalg.norm(r, axis=1), 0, 1))
    lo, hi = np.maximum(a[0], angle - half), np.minimum(a[1], angle + half)
    # El filo no corta el segmento si una misma recta lo separa de ambos puntos.
    clear = np.maximum(lo[i], lo[j]) <= np.minimum(hi[i], hi[j])
    i, j = i[clear], j[clear]
    if len(i) == 0:
        raise ValueError("No visible pairs")
    row = dict(u=f["u"], pairs=len(i), centers=len(q))
    for col in ("p", "p_local"):
        val = p[col][front] / 1000
        diff = val[i] - val[j]
        row[col + "_jump2"] = np.dot(diff, diff)
        row[col + "_q99jump"] = np.quantile(abs(diff), 0.99)
        row[col + "_opposed"] = np.sum((val[i] * val[j] < 0) & (abs(diff) > 2))
    row["eta_max"] = np.max(abs(p["eta"]))
    return row


def summarize(rows, start, end):
    a = [r for r in rows if start - 1e-6 <= r["u"] <= end + 1e-6]
    n = sum(r["pairs"] for r in a)

    def rms(name):
        return np.sqrt(sum(r[name + "_jump2"] for r in a) / n)

    return dict(
        start=start,
        end=end,
        n=n,
        jump_GPa=rms("p"),
        raw_jump_GPa=rms("p_local"),
        opposed_pct=100 * sum(r["p_opposed"] for r in a) / n,
        q99jump_GPa=np.mean([r["p_q99jump"] for r in a]),
        eta_max=max(r["eta_max"] for r in a),
    )


def temporal(d):
    r = read(d / "trace.csv")
    for lag in (0.1, 1.0):
        a = r[r["lag_um"] == lag]
        if len(a) != 1501 - int(100 * lag):
            raise ValueError("Missing samples")
        n = a["count"].sum()
        yield dict(
            case=d.name,
            lag_um=lag,
            count=int(n),
            samples=len(a),
            rms_MPa=1e3 * np.sqrt(a["sum_detail2"].sum() / n),
            max_MPa=1e3 * a["max_abs_detail"].max(),
            relative_rms=np.sqrt(a["sum_detail2"].sum() / a["sum_p2"].sum()),
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--trace-root", type=Path)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    all_stats = []
    for d in args.runs:
        cfg = list(map(float, (d / "inputs").read_text().split()))
        rows = []
        for f in read(d / "frames.csv")[1:]:
            p = read(d / ("s%04d.csv" % f["frame"]))
            rows.append(local(f, p, cfg[11], cfg[12], cfg[0] / cfg[1]))
        write(args.out / (d.name + "_pairs.csv"), rows)
        for start, end in [(10, 400), (300, 330), (10, 600), (10, 1000), (900, 1000)]:
            if end <= rows[-1]["u"] + 1e-6:
                all_stats.append(dict(case=d.name, **summarize(rows, start, end)))
    write(args.out / "jumps.csv", all_stats)
    if args.trace_root:
        write(
            args.out / "temporal.csv",
            [s for f in sorted(args.trace_root.glob("*/trace.csv")) for s in temporal(f.parent)],
        )
