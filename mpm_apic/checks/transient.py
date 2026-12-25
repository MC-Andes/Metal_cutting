"""Mide cuánto cambia la presión de cada partícula a igual distancia de avance."""

import argparse
from pathlib import Path
import numpy as np
from compara import read, write


def trace(d):
    data = read(d / "trace.csv")
    if not len(data):
        raise ValueError(d)
    for start in np.unique(100 * np.floor(data["u_center"] / 100)):
        for lag in (0.1, 1.0):
            z = data[(data["lag_um"] == lag) & (abs(data["u_center"] - start - 15) < 15)]
            n = z["count"].sum()
            assert len(z) == 1501 - int(100 * lag) and n > 0
            out = dict(
                case=d.name,
                start_um=start,
                lag_um=lag,
                n=int(n),
                RMS_MPa=1e3 * np.sqrt(z["sum_detail2"].sum() / n),
                max_MPa=1e3 * z["max_abs_detail"].max(),
            )
            if "sum_drive2" in z.dtype.names:
                out.update(
                    drive_RMS_MPa=1e3 * np.sqrt(z["sum_drive2"].sum() / n),
                    max_drive_MPa=1e3 * z["max_drive_detail"].max(),
                )
            yield out


def trial(d, base):
    args = (d / "inputs").read_text().split()
    w = read(d / "waves.csv")
    r = read(d / "history.csv")
    assert len(w) == 4 and w["u"][0] == 300 and w["u"][-1] == 330
    orig = base[abs(base["u"] - 300) < 1e-7]
    assert len(orig) == 1
    dt = np.diff(r["t"], prepend=orig["t"][0])
    work = w["work_J"][-1] - w["work_J"][0]
    fc = np.average(r["Fx"], weights=dt)
    ff = -np.average(r["Fy"], weights=dt)
    assert abs(fc * 30e-6 - work) < 1.0e-10
    z = list(trace(d))
    return dict(
        case=d.name,
        gradDiv=args[-3],
        sweep=args[-2],
        cap=args[-1],
        Fc=fc,
        Ff=ff,
        defect_pct=100 * (r["defect"][-1] - orig["defect"][0]) / work,
        loss_pct=100 * w["grad_div_work_J"][-1] / work,
        max_added_MPa=w["max_added_MPa"][-1],
        limited=int(w["limited"][-1]),
        drive_max_GPa=w["force_max_MPa"][-1] / 1.0e3,
        drive_min_GPa=w["force_min_MPa"][-1] / 1.0e3,
        rms01=z[0]["RMS_MPa"],
        rms1=z[1]["RMS_MPa"],
        drive01=z[0]["drive_RMS_MPa"],
        drive1=z[1]["drive_RMS_MPa"],
        max01=z[0]["max_MPa"],
        maxDrive01=z[0]["max_drive_MPa"],
        err=r["errV"].max(),
        gap_um=r["minGap"].min(),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("original", type=Path)
    ap.add_argument("output", type=Path)
    a = ap.parse_args()
    base = read(a.original / "history.csv")
    rows = [trial(p.parent, base) for p in sorted(a.root.glob("T*/trace.csv"))]
    for r in rows:
        print(
            "{case:10} {Fc:.1f} {Ff:.1f} dE {defect_pct:.2f} peak {drive_max_GPa:.2f} RMS {rms01:.2f} {rms1:.2f} drive {drive01:.2f} {drive1:.2f}".format(
                **r
            )
        )
    write(a.output, rows)
