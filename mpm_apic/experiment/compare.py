"""Compara las fuerzas medias de corte con los ensayos de acero Ck45."""

from pathlib import Path
import argparse
import csv


def records(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def comparison(stats, fields, refs, bulk=False):
    cases = {r["case"]: r for r in records(stats)}
    chips = {r["case"]: r for r in records(fields)}
    result = []
    for row in records(refs):
        test = row["test_id"]
        case = "W" + test[1:] if bulk else test
        model = cases[case]
        if float(model["S"]) != 1 or float(model["end_um"]) != 1000 or float(model["span_um"]) != 100:
            raise ValueError("Expected the 900-1000 um interval and physical mass")
        if float(model["mu"]) != 0.35 or int(model["vis"]) != 1 or row["force_status"] != "ok":
            raise ValueError(test)
        chip = chips[case]
        if float(chip["u"]) != 1000:
            raise ValueError("Incomplete chip path")
        r = {"case": case, "radius_um": float(row["edge_radius_um"])}
        for key in ("Fc", "Ff"):
            ref = float(row[key + "_N_per_mm"])
            value = float(model[key])
            r.update(
                {
                    key + "_exp": ref,
                    key + "_sd": float(row["sd_" + key + "_N_per_mm"]),
                    key + "_MPM": value,
                    key + "_err_pct": 100 * (value / ref - 1),
                }
            )
        r["thickness_exp_um"] = row["avg_chip_um"]
        r["trunk_MPM_um"] = chip["t200"]
        r["trunk_err_pct"] = (
            100 * (float(chip["t200"]) / float(row["avg_chip_um"]) - 1)
            if row["avg_chip_um"] and chip["t200"]
            else ""
        )
        result.append(r)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stats", type=Path)
    ap.add_argument("fields", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--bulk", action="store_true", help="Use W0123, W0124 and W0125")
    args = ap.parse_args()
    rows = comparison(args.stats, args.fields, Path(__file__).parent / "ck45_30mmin.csv", args.bulk)
    with args.output.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
