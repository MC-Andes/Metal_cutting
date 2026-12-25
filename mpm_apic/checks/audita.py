"""Cotejo independiente de exportaciones. Uso: python -B audita.py caso1 caso2 ... [--out balances]"""

import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np

K = 205e9 / (3 * 0.42)
G = 205e9 / (2 * 1.29)
V = 25.0 / 60
rho, cp, beta, T0 = 7870.0, 486.0, 0.9, 293.15


def read(f):
    with f.open() as fd:
        names = fd.readline().strip().split(",")
    d = np.loadtxt(f, delimiter=",", skiprows=1, ndmin=2)
    if not np.isfinite(d).all():
        raise ValueError(f"Valor no finito en {f}")
    return dict(zip(names, d.T))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def gap(x, y, u, R=25.0, angle=10.0):
    rx = x - u + R
    ry = y - 500 - R
    theta = np.rad2deg(np.arctan2(ry, rx))
    rake = rx * np.cos(np.deg2rad(angle)) + ry * np.sin(np.deg2rad(angle))
    relief = -rx * np.sin(np.deg2rad(7)) - ry * np.cos(np.deg2rad(7))
    return np.where((theta >= -97) & (theta <= angle), np.hypot(rx, ry), np.maximum(rake, relief)) - R


def maxabs(x):
    return float(np.max(np.abs(x)))


def audit(folder, out):
    path = folder / "inputs"
    fields = path.read_text().split()
    h, pp, S, mu, cfl, offset, avg, phase, spacing, target = map(float, fields[:10])
    if avg != 0:
        raise ValueError("Unsupported projected increment")
    if len(fields) not in (10, 15, 18, 21, 24):
        raise ValueError("Unknown simulation mode")
    H = float(fields[17]) if len(fields) >= 18 else 0.0
    speed, R, angle = map(float, fields[10:13]) if len(fields) >= 13 else (25.0, 25.0, 10.0)
    V = speed / 60
    D = h / pp
    vol = (D * 1e-6) ** 2 * 1.0e-3
    m = vol * rho * S * S
    if (folder / "sha256").exists():
        manifest = {
            f: checksum
            for checksum, f in (line.split() for line in (folder / "sha256").read_text().splitlines())
        }
        for p in [path, *folder.glob("*.csv")]:
            if p.name in manifest:
                assert manifest[p.name] == sha(p), p
    f = read(folder / "frames.csv")
    r = read(folder / "history.csv")
    if len(fields) >= 18:
        assert np.min(np.diff(r["volLoss"], prepend=0.0)) >= -1e-14
        assert maxabs(r["etaNet"]) < 1e-8 and maxabs(r["etaNetMax"]) < 1e-10
        if float(fields[15]) == 0:
            assert maxabs(r["maxEta"]) == 0
    assert np.all(np.diff(r["step"]) > 0) and np.all(np.diff(f["t"]) > 0)
    assert maxabs(r["t"] * (V * 1e6) - r["u"]) < 1.0e-8
    rows = []
    labels = None
    work = np.cumsum(np.diff(r["t"], prepend=0) * V * r["Fx"])
    for idx, t, u in zip(f["frame"].astype(int), f["t"], f["u"]):
        p = read(folder / f"s{idx:04}.csv")
        if idx == 0:
            labels = np.column_stack([p["X"], p["Y"]])
            last_alpha = p["alpha"]
            assert np.array_equal(labels, np.column_stack([p["x"], p["y"]]))
            length = p["X"].max() + D * 0.5
            height = p["Y"].max() + D * 0.5
            assert abs(height - 600) < 1e-7 and length > 0
            px, py = round(length / D), round(height / D)
            assert px * py == len(labels)
            assert maxabs(labels[:, 0] - D * (0.5 + np.arange(len(labels)) % px)) < 1.0e-7
            assert maxabs(labels[:, 1] - D * (0.5 + np.arange(len(labels)) // px)) < 1.0e-7
            # Dimensiones prescritas. Los CSV redondean la posición a 12 cifras.
            target_L = (
                float(fields[18])
                if len(fields) >= 21
                else (2400.0 if folder.name.startswith("G") else 1500.0)
            )
            assert abs(length - target_L) < 1e-7
            length, height = target_L, 600.0
            assert abs(len(labels) * vol * rho - length * height * 1e-12 * 1.0e-3 * rho) < 1e-17
            continue
        assert np.array_equal(labels, np.column_stack([p["X"], p["Y"]]))
        assert np.all(last_alpha <= p["alpha"])
        last_alpha = p["alpha"]
        i = np.argmin(abs(r["t"] - t))
        assert abs(r["t"][i] - t) < 1e-14
        x, y, j, T = p["x"], p["y"], p["J"], p["T"]
        assert np.min(j) > 0 and 0 < np.min(T) <= np.max(T) < 1733.0
        eta = p["eta"] if len(fields) >= 18 else np.zeros_like(j)
        if len(fields) >= 18:
            assert maxabs(p["p_local"] * 1e6 + K * np.log(j) / j) < 5
            assert abs(eta.sum()) < 1.0e-8
            assert maxabs(eta) <= r["maxEta"][i] + 1e-9
        EE = vol * np.sum(
            K * 0.5 * ((np.log(j) + eta) ** 2 + H * eta**2) + (1e6 * p["q"] * j) ** 2 / (6 * G)
        )
        Q = vol * rho * cp * np.sum(T - T0)
        Qext = Q - beta * r["plastic"][i] - 0.9 * r["friction"][i]
        transl = 0.5 * m * np.sum(p["vx"] ** 2 + p["vy"] ** 2)
        kinetic = r["Kin"][i]
        defect = kinetic + EE + (1 - beta) * r["plastic"][i] + Q + 0.1 * r["friction"][i] - work[i]
        d = gap(x, y, u, R, angle) - offset * D
        active = p["contact"] > 0
        assert active.sum() == r["count"][i]
        assert min(transl, kinetic - transl) > -1e-12
        bottom = abs(p["Y"] - D / 2) < 1e-7
        assert bottom.any()
        row = dict(
            frame=int(idx),
            advance_um=u,
            Eel_J=EE,
            Eel_diff_J=EE - r["elastic"][i],
            heat_J=Q,
            heat_diff_J=Q - r["heat"][i],
            heat_balance_J=Qext,
            Kin_trans_J=transl,
            Kin_affine_inferred_J=kinetic - transl,
            work_J=work[i],
            work_diff_J=work[i] - r["W"][i],
            defect_J=defect,
            defect_diff_J=defect - r["defect"][i],
            pressure_error_Pa=maxabs(p["p"] * 1e6 + K * (np.log(j) + eta) / j),
            min_gap_um=np.min(d),
            max_active_gap_um=maxabs(d[active]) if active.any() else 0,
            bottom_displ_um=np.max(np.hypot(x[bottom] - p["X"][bottom], y[bottom] - p["Y"][bottom])),
            volume_change_frac=j.mean() - 1,
        )
        rows.append(row)
    if not rows:
        raise ValueError("Se requieren exportaciones tras el inicio")
    last = rows[-1]
    e = last["work_J"]
    k = -1
    assert abs(r["u"][k] - last["advance_um"]) < 1e-7
    idx = np.flatnonzero(r["u"] <= last["advance_um"] - 100 + 1e-6)
    if not len(idx) and abs(last["advance_um"] - 100) > 1e-6:
        raise ValueError("Se requieren 100 µm o más para el contraste incremental")
    i = idx[-1] if len(idx) else None
    delta = lambda name: r[name][k] - (r[name][i] if i is not None else 0.0)
    summary = dict(
        run=folder.name,
        inputs=fields,
        spacing_um=D,
        length_um=length,
        particles=len(labels),
        mass_kg=vol * rho * len(labels),
        inertia_scale=S**2,
        frames=len(rows) + 1,
        target_um=target,
        end_um=last["advance_um"],
        steps=int(r["step"][k]),
        W_J=e,
        defect_J=last["defect_J"],
        defect_fraction=last["defect_J"] / e,
        last_interval_um=delta("u"),
        last_work_J=delta("W"),
        last_defect_J=delta("defect"),
        last_defect_fraction=delta("defect") / delta("W") if delta("W") != 0 else None,
        relative_kinetic=r["Kin"][k] / e,
        relative_momentum_error=maxabs(r["momentum"]) / (e / V),
        min_gap_all_um=np.min(r["minGap"]),
        contact_errV_m_s=np.max(r["errV"]),
        max_iter=int(np.max(r["maxIter"])),
        max_pressure_MPa=np.max(r["pmax"]),
        min_pressure_MPa=np.min(r["pmin"]),
        max_T_K=np.max(r["maxT"]),
        min_T_K=np.min(r["minT"]) if "minT" in r else None,
        max_error={
            name: maxabs([row[name] for row in rows])
            for name in [
                "Eel_diff_J",
                "heat_diff_J",
                "heat_balance_J",
                "work_diff_J",
                "defect_diff_J",
                "pressure_error_Pa",
                "max_active_gap_um",
            ]
        },
        max_bottom_displ_um=max(row["bottom_displ_um"] for row in rows),
        max_volume_change=maxabs([row["volume_change_frac"] for row in rows]),
    )
    if len(fields) >= 18:
        summary.update(
            volume_loss_J=r["volLoss"][k],
            volume_loss_fraction=r["volLoss"][k] / e,
            eta_net_max=maxabs(r["etaNet"]),
            max_eta=r["maxEta"][k],
            p_low_all_MPa=r["pLowAll"][k],
            p_high_all_MPa=r["pHighAll"][k],
            raw_low_MPa=r["rawLow"][k],
            raw_high_MPa=r["rawHigh"][k],
            remaining_delta_fraction=(r["delta"][k] + r["volLoss"][k]) / e,
        )
    if "p2g" in r:
        summary.update({name + "_fraction": r[name][k] / e for name in ("p2g", "g2p", "lossN", "delta")})
        inferred = r["delta"] - r["defect"] - r["p2g"] - r["g2p"] - r["lossN"]
        summary["nodal_inferred_fraction"] = inferred[k] / e
        if "nodal" in r:
            summary["nodal_fraction"] = r["nodal"][k] / e
            summary["max_closure_J"] = maxabs(inferred - r["nodal"])
    assert summary["max_error"]["pressure_error_Pa"] < 5
    assert summary["max_error"]["defect_diff_J"] < 1e-8
    assert summary["max_error"]["heat_balance_J"] < 1e-8
    assert summary["max_error"]["max_active_gap_um"] < 1e-5
    assert summary["min_gap_all_um"] >= -1e-6
    assert summary["contact_errV_m_s"] <= 1.000000001e-9
    assert (
        abs(target - last["advance_um"]) < 1e-6 and abs(last["advance_um"] * 1e-6 / V - r["t"][-1]) < 1e-12
    )
    with (out / (folder.name + "_frames.csv")).open("w") as file:
        table = csv.DictWriter(file, fieldnames=rows[0].keys())
        table.writeheader()
        table.writerows(rows)
    (out / (folder.name + ".json")).write_text(json.dumps(summary, indent=2, allow_nan=False))
    print(
        folder.name,
        "u",
        last["advance_um"],
        "defect",
        summary["defect_fraction"],
        "last",
        summary["last_defect_fraction"],
        "errors",
        summary["max_error"],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "balances")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for folder in args.folder:
        audit(folder, args.out)
