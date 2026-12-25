"""Mide presión, movimiento del metal y área de la viruta cerca del filo."""

from pathlib import Path
import numpy as np
from compara import write, read


def bands(P, h, lower, upper):
    # Dividir el área por la longitud curva solo donde se distingue un tramo por altura.
    y = P["y"] - 600
    if y.max() < upper + h:
        return None
    edges = np.linspace(lower, upper, 1 + int(round((upper - lower) / 50)))
    area = 0
    xb = []
    for a, b in zip(edges, edges[1:]):
        c = (y >= a) & (y < b)
        if c.sum() < 4:
            return None
        J = P["J"][c]
        xb.append(np.average(P["x"][c], weights=J))
        area += h * h * J.sum()
    ds = np.hypot(np.diff(xb), np.diff(edges)[:-1])
    return area / (ds.sum() + 0.5 * (ds[0] + ds[-1]))


def analyze(d):
    pars = list(map(float, (d / "inputs").read_text().split()))
    D = pars[0] / pars[1]
    speed, R, rake = pars[10:13] if len(pars) > 10 else (25, 25, 10)
    frames = read(d / "frames.csv")
    stats = []
    for f in frames[1:]:
        p = read(d / ("s%04d.csv" % f["frame"]))
        # control region, fixed to tool and shared by runs
        dx = p["x"] - f["u"]
        front = (abs(dx) < 150) & (abs(p["y"] - 550) < 100)
        sig = p["p"] / 1000
        z = sig[front]
        n = z.size
        if not n:
            raise ValueError(d)
        y = p["y"] - 600
        i = np.argmax(sig)
        contact = p["contact"].astype(bool)
        apex = np.array([f["u"] - R, 500 + R])
        r = np.array([p["x"][i], p["y"][i]]) - apex
        ids = front & (abs(sig) > 5.0)
        stats.append(
            dict(
                case=d.name,
                u=f["u"],
                front=n,
                pmean=z.mean(),
                q99abs=np.quantile(abs(z), 0.99),
                rms=np.sqrt((z * z).mean()),
                gt5=ids.sum(),
                pmin=sig.min(),
                pmax=sig.max(),
                contact=contact.sum(),
                max_on_contact=int(contact[i]),
                max_X=p["X"][i],
                max_Y=p["Y"][i],
                max_dx=dx[i],
                max_y=p["y"][i],
                max_dist=np.linalg.norm(r),
                peak_J=p["J"][i],
                Jmean=p["J"].mean(),
                height=y.max(),
                t150=bands(p, D, 50, 200),
                t200=bands(p, D, 50, 250),
                t250=bands(p, D, 50, 300),
                tcore=bands(p, D, 100, 300),
                above700=(y >= 100).sum(),
                above750=(y >= 150).sum(),
                xmin=p["x"].min(),
                xmax=p["x"].max(),
            )
        )
    return stats


def visibility(d, n):
    log = next(d.glob("slurm-*.out"), d / "run.log")
    if not log.is_file():
        return {}
    lines = [x.split()[1:] for x in log.read_text().splitlines() if x.startswith("VIS frame ")]
    if not lines:
        return {}
    v = lines[-1]
    rec = {k: float(x) for k, x in zip(v[::2], v[1::2])}
    hist = read(d / "history.csv")
    if rec["residual"] != 0 or rec["frame"] != len(read(d / "frames.csv")) - 1:
        raise ValueError(d)
    rec["step_count"] = int(hist["step"][-1])
    for k in ("blocked", "collateral"):
        rec[k + "_per_million"] = rec[k] / (n * rec["step_count"]) * 1e6
    return dict(case=d.name, **rec)


def main():
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    vis = []
    summ = []
    for name in args.runs:
        d = Path(name)
        c = analyze(d)
        write(out / (d.name + ".csv"), c)
        v = visibility(d, len(read(d / "s0000.csv")))
        if v:
            vis.append(v)
        tail = c[-11:]
        rev = c[-1]["u"] - c[-11]["u"]
        D = float((d / "inputs").read_text().split()[0]) / float((d / "inputs").read_text().split()[1])
        r = dict(
            case=d.name,
            u=c[-1]["u"],
            front_gt5=100 * sum(row["gt5"] for row in c) / sum(row["front"] for row in c),
            flux700=(c[-1]["above700"] - c[-11]["above700"]) * D * D / (100 * rev),
            flux750=(c[-1]["above750"] - c[-11]["above750"]) * D * D / (100 * rev),
            max_p_snapshot=max(row["pmax"] for row in c),
            contact_at_pmax=max(c, key=lambda x: x["pmax"])["max_on_contact"],
        )
        for k in ("rms", "q99abs", "t150", "t200", "t250", "tcore", "height", "contact"):
            arr = [z[k] for z in tail if z[k] is not None]
            r[k] = np.mean(arr) if len(arr) == 11 else None
        summ.append(r)
        print(d.name, r["flux700"], r["t200"], r["q99abs"])
    write(out / "resumen.csv", summ)
    if vis:
        write(out / "visibilidad.csv", vis)


if __name__ == "__main__":
    main()
