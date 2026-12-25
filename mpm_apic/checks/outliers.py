"""Localiza la mayor diferencia de área y conserva los cambios de signo."""

from pathlib import Path
import argparse
import numpy as np
from compara import read, write


def locate(d):
    a = list(map(float, (d / "inputs").read_text().split()))
    dp = a[0] / a[1]
    u = a[9]
    if u != 1000:
        return []
    p = read(d / "s0100.csv")
    nx = len(np.unique(p["X"]))
    t = np.arange(len(p)).reshape(-1, nx)[:-1, :-1].ravel()
    ids = t[:, None] + [0, 1, 1 + nx, nx]
    v = p[ids]
    center = v["y"].mean(1)
    ref = v["Y"].mean(1)
    mask = (center >= 650) & (center < 850) & (ref > 500) & (ref < 600)
    v = v[mask]
    ids = ids[mask]
    x, y = v["x"], v["y"]
    area = (x * np.roll(y, -1, axis=1) - y * np.roll(x, -1, axis=1)).sum(1) / 2
    physical = v["J"].mean(1) * dp**2
    err = abs(area - physical)
    inner = (y.min(1) >= 650) & (y.max(1) < 850)
    result = []
    for subset, keep in [("all", np.ones(len(v), dtype=bool)), ("interior", inner)]:
        indices = np.where(keep)[0]
        for rank, k in enumerate(indices[np.argsort(-err[indices])[:5]], start=1):
            pts = np.column_stack((x[k], y[k]))
            edge = np.linalg.norm(pts - np.roll(pts, 1, axis=0), axis=1)
            rec = dict(
                case=d.name,
                subset=subset,
                n=len(indices),
                rank=rank,
                ratio=area[k] / physical[k],
                contribution_pct=100 * err[k] / err[indices].sum(),
                relative_L1=err[indices].sum() / physical[indices].sum(),
                longest_edge_um=edge.max(),
                in_band=int(inner[k]),
            )
            for j in range(4):
                rec["id" + str(j)] = ids[k, j]
                for col in ["X", "Y", "x", "y"]:
                    rec[col + str(j)] = v[col][k, j]
            result.append(rec)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", nargs="+", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    rows = [r for d in a.runs for r in locate(d)]
    if rows:
        a.out.mkdir(parents=True, exist_ok=True)
        write(a.out / "outliers.csv", rows)
