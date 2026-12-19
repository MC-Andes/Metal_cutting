"""Run a versioned physical-mass APIC case into a new directory. Python 3.9+."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
INPUT = ROOT.parent / "cases/cutting2d/mpm_ck45_current.json"
BASE_SHA = "2846a9e5f8664034502af32e681167433af4b3f99c29102d5cb388efa182987b"


def check_inputs():
    if hashlib.sha256(INPUT.read_bytes()).hexdigest() != BASE_SHA:
        raise ValueError("Review compiled geometry, material and boundary data for the updated reference case")
    geom = json.loads(INPUT.read_text())["geometry"]
    with (ROOT/"experiment/ck45_30mmin.csv").open(newline="") as file:
        refs = {r["test_id"]: r for r in csv.DictReader(file)}
    result = {}
    for row in (ROOT/"campaign.txt").read_text().splitlines():
        case, *args = row.split()
        h, ratio, scale, mu, cfl, off, mix, phase, spacing, target, speed, radius, rake, mls, vis = map(float, args)
        test = "V0125" if case == "VVmu" else case
        if test in refs:
            r = refs[test]
            expected = float(r["vc_m_min"]), float(r["edge_radius_um"]), 0.
            if float(r["feed_mm_rev"]) != .1 or r["force_status"] != "ok":
                raise ValueError(test)
        else:
            expected = geom["tool_speed"]*60, geom["edge_radius"]*1e6, geom["rake_angle_deg"]
        if case in result or not all(math.isclose(a,b) for a,b in zip((speed,radius,rake), expected)):
            raise ValueError(case)
        if (scale, mix, mls, h/ratio, spacing, off, cfl) != (1,0,0,12.5,10,.5,.32):
            raise ValueError(row)
        if (vis != (case!="VVgrid") or phase != (.5 if case=="VVphase" else 0)
                or mu != (.5 if case=="VVmu" else .35)
                or target != (600 if case=="VVmu" else 400 if case in ("VVgrid","VVvis","VVmid","VVphase") else 1000)):
            raise ValueError(row)
        result[case] = args
    if set(result) != {"VV25","VVvis","VVmid","VVgrid","VVphase","VVmu","V0123","V0124","V0125"}:
        raise ValueError("Incomplete campaign")
    # The new formulation starts from the same reference geometry, dp and mass.
    bulk = {"W0123":"V0123", "W0124":"V0124", "W0125":"V0125", "W25":"VV25",
            "Wsoft":"V0124", "Wdt":"V0124", "Wphase":"V0124", "Xc0":"V0124", "Wref":"V0124"}
    remaining = set(bulk)
    for row in (ROOT/"bulk_cases.txt").read_text().splitlines():
        case, *args = row.split()
        if case not in remaining:
            raise ValueError(row)
        remaining.remove(case)
        expected = list(map(float, result[bulk[case]]))
        expected[0:2] = [25, 2]
        if case == "Wref":
            expected[0], expected[9] = 20, 400
        if case == "Wdt":
            expected[4], expected[9] = .16, 400
        if case == "Wphase":
            expected[7], expected[9] = .5, 600
        controls = [0,2,0] if case == "Xc0" else [5,2,.5 if case=="Wsoft" else 1]
        if list(map(float,args)) != expected + controls:
            raise ValueError(row)
        result[case] = args
    if remaining:
        raise ValueError(remaining)
    return result


def main():
    cases = check_inputs()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=cases)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--compiler", default="c++")
    parser.add_argument("--slurm", action="store_true")
    parser.add_argument("--smoke", action="store_true", help="short integration, 0.1 micrometre")
    opt = parser.parse_args()
    dest = opt.dest.resolve()
    args = cases[opt.case].copy()
    if opt.smoke:
        args[9] = "0.1"
        if opt.slurm:
            parser.error("--smoke uses a local compiler")
    dest.mkdir(parents=True, exist_ok=False)
    for src in ("chip.cpp", "mat.hpp", "contact.hpp", "waves.hpp", "restart.hpp", "run.sh"):
        shutil.copy2(ROOT/src, dest)
    (dest/"inputs").write_text(" ".join(args)+"\n")
    if opt.slurm:
        subprocess.run(["sbatch", "--job-name=mpm-"+opt.case, "run.sh", *args], cwd=dest, check=True)
        return
    subprocess.run([opt.compiler,"-std=c++17","-O3","-ffp-contract=off","-fno-math-errno","chip.cpp","-o","chip"],cwd=dest,check=True)
    with (dest/"run.log").open("w") as log:
        subprocess.run(["./chip",*args],cwd=dest,check=True,stdout=log)
    with (dest/"history.csv").open() as f:
        last = list(csv.DictReader(f))[-1]
    if not math.isclose(float(last["u"]),float(args[9]),abs_tol=1e-8):
        raise RuntimeError("Incomplete advance")
    print(opt.case, last["step"], "steps,",last["u"],"um")


if __name__ == "__main__":
    main()
