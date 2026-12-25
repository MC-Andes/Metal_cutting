"""Promedia fuerzas según el tiempo y suma las pérdidas de energía."""

from pathlib import Path
import csv
import numpy as np


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, ndmin=1)


def measure(d, end=None, span=100):
    raw = read(d / "history.csv")
    args = list(map(float, (d / "inputs").read_text().split()))
    if end is None:
        end = args[9]
    speed = args[10] / 60 if len(args) > 10 else 25 / 60
    z = raw[raw["u"] <= end + 1.0e-7]
    assert abs(z["u"][-1] - end) < 1e-7, d
    a = end - span
    # Si un intervalo cruza el inicio de la ventana, contar solo la parte que queda dentro.
    weight = np.diff(np.maximum(z["t"], a * 1e-6 / speed), prepend=a * 1e-6 / speed)
    assert abs(weight.sum() - span * 1e-6 / speed) < 1e-12
    k = z[-1]
    fx = np.average(z["Fx"], weights=weight)
    fy = -np.average(z["Fy"], weights=weight)
    w = z["W"]
    start = max(0, np.searchsorted(z["u"], a - 1e-7))
    gain = z["W"][-1] - z["W"][start]
    assert abs(fx * span * 1e-6 - gain) < 1.0e-10
    bad = abs(z["defect"]) > (0.05 * w + 1e-12)
    out = dict(
        case=d.name,
        end_um=end,
        span_um=span,
        step=int(k["step"]),
        t_ms=k["t"] * 1000,
        h_um=args[0],
        spacing_um=args[0] / args[1],
        S=args[2],
        mu=args[3],
        mix=args[6],
        phase=args[7],
        vis=int(args[14]) if len(args) > 10 else 0,
        Fc=fx,
        Ff=fy,
        pmax_GPa=z["pmax"].max() / 1000,
        pmin_GPa=z["pmin"].min() / 1000,
        Jmin=z["minJ"].min(),
        Jmax=z["maxJ"].max(),
        Tmax_K=z["maxT"].max(),
        E_pct=100 * k["defect"] / k["W"],
        Ewindow_pct=100 * (k["defect"] - z["defect"][start]) / gain,
        E_over5_count=bad.sum(),
        last_E_over5_um=z["u"][bad].max(initial=0.0),
        iter_max=int(z["maxIter"].max()),
        errV=z["errV"].max(),
        gap_um=z["minGap"].min(),
    )
    for col in ("pLowAll", "pHighAll"):
        out[col + "_GPa"] = k[col] / 1000 if col in z.dtype.names else ""
    return out


def write(path, rows):
    with open(path, "w", newline="") as f:
        table = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def pilot(root):
    stats = [measure(d) for d in sorted(root.glob("*")) if (d / "history.csv").is_file()]
    write(root.parent / "pilotos.csv", stats)
    for r in stats:
        print(
            "{case:10s} p{pmax_GPa:5.1f} J[{Jmin:5.3f},{Jmax:5.3f}] E{E_pct:6.2f}%  {Fc:6.1f} {Ff:6.1f}".format(
                **r
            )
        )


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    runs = args.runs
    write(args.out / "fisica.csv", [measure(d) for d in runs])
    write(
        args.out / "ventanas.csv",
        [
            measure(d, i)
            for d in runs
            for i in range(200, round(float((d / "inputs").read_text().split()[9])) + 1, 100)
        ],
    )
    write(args.out / "control400.csv", [measure(d, 400) for d in runs])
