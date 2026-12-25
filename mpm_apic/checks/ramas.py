"""Compara la presión y el trabajo de pruebas que parten del mismo estado."""

from pathlib import Path
from compara import read, write
import numpy as np
import argparse


def contrast(d):
    t = read(d / "trace.csv")
    txt = next(d.glob("slurm*")).read_text().splitlines()
    branch = next(a for a in txt if a.startswith("BRANCH"))
    arg = list(map(float, branch.split()[1:]))
    keys = [
        "kappa",
        "tau_s",
        "visibility",
        "M",
        "Fc",
        "Ff",
        "defect_pct",
        "Maxwell_loss_pct",
        "bulk_loss_pct",
        "residual",
        "min_gap_um",
    ]
    assert len(arg) == len(keys)
    row = dict(case=d.name, **dict(zip(keys, arg)))
    row["peak_MPa"] = float(next(a for a in txt if a.startswith("Peak ")).split()[1])
    for lag in (0.1, 1.0):
        a = t[t["lag_um"] == lag]
        assert len(a) == 1501 - int(100 * lag)
        n = a["count"].sum()
        row["rms_MPa_" + str(lag)] = 1e3 * np.sqrt(a["sum_detail2"].sum() / n)
        row["max_MPa_" + str(lag)] = 1e3 * a["max_abs_detail"].max()
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path, help="directory containing ramas/<case>/trace.csv and Slurm logs")
    root = ap.parse_args().root
    rows = [contrast(f.parent) for f in sorted((root / "ramas").glob("*/trace.csv"))]
    write(root / "ramas.csv", rows)
