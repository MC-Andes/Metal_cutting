"""Localiza los vecinos de la partícula que registró el pico de presión."""

from pathlib import Path
import numpy as np, json
from scipy.spatial import cKDTree


def analyze(path):
    p = np.genfromtxt(path / "peak.csv", delimiter=",", names=True)
    q = np.column_stack([p["x"], p["y"]])
    i = np.argmax(p["p"])
    dist, idx = cKDTree(q).query(q[i], k=10)
    near = idx[1:]
    r = p[i]
    ans = {k: float(r[k]) for k in r.dtype.names}
    ans.update(
        nearest_um=dist[1],
        mean9_MPa=p["p"][near].mean(),
        min9_MPa=p["p"][near].min(),
        max9_MPa=p["p"][near].max(),
        opposite_sign=int((p["p"][near] < 0).sum()),
        contact9=int(p["contact"][near].sum()),
        max_other_MPa=float(np.partition(p["p"], -2)[-2]),
    )
    print(json.dumps(ans, indent=2))
    (path / "peak.json").write_text(json.dumps(ans, indent=2) + "\n")
    np.savetxt(
        path / "neighbors.csv",
        np.column_stack((dist, *[p[k][idx] for k in p.dtype.names])),
        delimiter=",",
        header="dist_um," + ",".join(p.dtype.names),
        comments="",
        fmt="%.10g",
    )


if __name__ == "__main__":
    import sys

    for d in sys.argv[1:]:
        analyze(Path(d))
