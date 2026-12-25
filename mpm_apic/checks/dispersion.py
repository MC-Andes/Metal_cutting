"""Busca grupos de partículas separados según la distancia entre sus centros."""

from scipy.spatial import cKDTree
import numpy as np
from scipy.sparse.csgraph import connected_components
from pathlib import Path
from compara import read, write
import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("runs", nargs="+", type=Path)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
out = args.out
out.mkdir(exist_ok=True, parents=True)
summ = []
for name in args.runs:
    d = Path(name)
    par = list(map(float, (d / "inputs").read_text().split()))
    h = par[0] / par[1]
    frames = read(d / "frames.csv")
    rows = []
    for f in frames:
        p = read(d / ("s%04d.csv" % f["frame"]))
        q = np.stack([p["x"], p["y"]], axis=1)
        tree = cKDTree(q)
        r = tree.query(q, k=2)[0][:, 1]
        comps, labels = connected_components(
            tree.sparse_distance_matrix(tree, 2.5 * h, output_type="coo_matrix"), directed=False
        )
        outside = len(p) - np.bincount(labels).max()
        v = np.hypot(p["vx"], p["vy"])
        k = np.argmax(v)
        rows.append(
            dict(
                case=d.name,
                u=f["u"],
                max_v=v[k],
                initial_X=p["X"][k],
                initial_Y=p["Y"][k],
                max_dist_over_dp=r.max() / h,
                n_over_2=(r > 2 * h).sum(),
                n_over_3=(r > 3 * h).sum(),
                n_over_5=(r > 5 * h).sum(),
                outside_main=outside,
                n_over_2m_s=(v > 2).sum(),
                n_ahead_above=((p["x"] > f["u"] + 400) & (p["y"] > 750)).sum(),
                x_max=p["x"].max(),
                y_max=p["y"].max(),
            )
        )
    write(out / (d.name + "_dispersion.csv"), rows)
    summ.append(
        dict(
            case=d.name,
            **{
                k: max(r[k] for r in rows)
                for k in (
                    "max_v",
                    "max_dist_over_dp",
                    "n_over_2",
                    "n_over_3",
                    "n_over_5",
                    "n_over_2m_s",
                    "outside_main",
                    "n_ahead_above",
                    "x_max",
                    "y_max",
                )
            },
        )
    )
    print(summ[-1])
write(out / "dispersion.csv", summ)
