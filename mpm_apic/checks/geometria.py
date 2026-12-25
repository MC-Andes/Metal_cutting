"""Compara el área entre cuatro vecinos con el volumen que calcula el modelo."""

from pathlib import Path
import numpy as np
from compara import read, write


def area_test(p, dp, lo, hi, interior=False):
    # Los vecinos iniciales sirven para comprobar el área. No condicionan el movimiento.
    nx = len(np.unique(p["X"]))

    def mid(a):
        r = a.reshape(-1, nx)
        return (r[:-1, :-1] + r[:-1, 1:] + r[1:, :-1] + r[1:, 1:]) / 4

    def deriv(a):
        r = a.reshape(-1, nx)
        h = (r[:, 1:] - r[:, :-1]) / dp
        v = (r[1:, :] - r[:-1, :]) / dp
        return (h[:-1] + h[1:]) / 2, (v[:, :-1] + v[:, 1:]) / 2

    assert np.allclose(deriv(p["X"])[0], 1) and np.allclose(deriv(p["Y"])[1], 1)
    xX, xY = deriv(p["x"])
    yX, yY = deriv(p["y"])
    jac = xX * yY - xY * yX
    z = p["y"] - 600
    in_band = (mid(z) >= lo) & (mid(z) < hi)
    # Usar solo cuadrados completos del mismo lado del corte.
    cells = in_band & (mid(p["Y"]) > 500) & (mid(p["Y"]) < 600)
    if interior:
        cells &= mid(((z >= lo) & (z < hi)).astype(float)) == 1
    a = jac[cells]
    j = mid(p["J"])[cells]
    if not len(a):
        return None
    return [
        len(a),
        np.mean(a <= 0),
        np.median(a / j),
        np.quantile(a / j, 0.10),
        np.quantile(a / j, 0.90),
        np.mean(abs(a / j - 1) > 0.05),
        a.sum() / j.sum(),
        np.sum(abs(a - j)) / j.sum(),
    ]


import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("runs", nargs="+", type=Path)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
out = args.out
out.mkdir(exist_ok=True, parents=True)
rows = []
inner = []
for name in args.runs:
    d = Path(name)
    frames = read(d / "frames.csv")
    if frames[-1]["u"] < 399.99:
        continue
    h, ratio = map(float, (d / "inputs").read_text().split()[:2])
    for f in frames:
        if f["u"] < 399.99 or (400.01 < f["u"] < 899.99 and abs(f["u"] - 600) > 1e-5):
            continue
        p = read(d / ("s%04d.csv" % f["frame"]))
        for interior, table in [(False, rows), (True, inner)]:
            val = area_test(p, h / ratio, 50, 250 if f["u"] >= 899.99 else 150, interior)
            if val:
                table.append(
                    dict(
                        case=d.name,
                        u=f["u"],
                        count=val[0],
                        nonpositive_frac=val[1],
                        median_Jgeom_over_J=val[2],
                        p10=val[3],
                        p90=val[4],
                        beyond_five_pct_frac=val[5],
                        signed_area_ratio=val[6],
                        relative_L1=val[7],
                    )
                )
    if rows:
        print(rows[-1])
write(out / "geometria.csv", rows)
if inner:
    write(out / "interior.csv", inner)
