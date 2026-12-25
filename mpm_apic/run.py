"""Ejecuta un caso de hasta 1 mm en una carpeta nueva."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "casos/mpm_ck45_current.json"
BASE_SHA = "2846a9e5f8664034502af32e681167433af4b3f99c29102d5cb388efa182987b"


def prepare(dest, args, script):
    """Guarda el código y los datos de cada cálculo en una carpeta nueva."""
    dest.mkdir(parents=True, exist_ok=False)
    for src in ("chip.cpp", "mat.hpp", "contact.hpp", "waves.hpp", "restart.hpp", script):
        shutil.copy2(ROOT / src, dest)
    (dest / "inputs").write_text(" ".join(args) + "\n")


def check_inputs():
    """Comprueba geometría, masa y velocidad antes de compilar."""
    if hashlib.sha256(INPUT.read_bytes()).hexdigest() != BASE_SHA:
        raise ValueError("Cambió el caso base. Revisa las medidas, el material y el apoyo.")
    geom = json.loads(INPUT.read_text())["geometry"]
    with (ROOT / "experiment/ck45_30mmin.csv").open(newline="") as file:
        refs = {r["test_id"]: r for r in csv.DictReader(file)}
    result = {}
    for row in (ROOT / "casos/campaign.txt").read_text().splitlines():
        case, *args = row.split()
        h, ratio, scale, mu, cfl, off, mix, phase, spacing, target, speed, radius, rake, mls, vis = map(
            float, args
        )
        test = "V0125" if case == "VVmu" else case
        if test in refs:
            r = refs[test]
            expected = float(r["vc_m_min"]), float(r["edge_radius_um"]), 0.0
            if float(r["feed_mm_rev"]) != 0.1 or r["force_status"] != "ok":
                raise ValueError(test)
        else:
            expected = geom["tool_speed"] * 60, geom["edge_radius"] * 1e6, geom["rake_angle_deg"]
        if case in result or not all(math.isclose(a, b) for a, b in zip((speed, radius, rake), expected)):
            raise ValueError(case)
        if (scale, mix, mls, h / ratio, spacing, off, cfl) != (1, 0, 0, 12.5, 10, 0.5, 0.32):
            raise ValueError(row)
        if (
            vis != (case != "VVgrid")
            or phase != (0.5 if case == "VVphase" else 0)
            or mu != (0.5 if case == "VVmu" else 0.35)
            or target
            != (600 if case == "VVmu" else 400 if case in ("VVgrid", "VVvis", "VVmid", "VVphase") else 1000)
        ):
            raise ValueError(row)
        result[case] = args
    if set(result) != {"VV25", "VVvis", "VVmid", "VVgrid", "VVphase", "VVmu", "V0123", "V0124", "V0125"}:
        raise ValueError("Faltan casos de referencia")
    # Los casos W mantienen la masa y la separación de las partículas de V.
    bulk = {
        "W0123": "V0123",
        "W0124": "V0124",
        "W0125": "V0125",
        "W25": "VV25",
        "Wsoft": "V0124",
        "Wdt": "V0124",
        "Wphase": "V0124",
        "Xc0": "V0124",
        "Wref": "V0124",
    }
    remaining = set(bulk)
    for row in (ROOT / "casos/bulk_cases.txt").read_text().splitlines():
        case, *args = row.split()
        if case not in remaining:
            raise ValueError(row)
        remaining.remove(case)
        expected = list(map(float, result[bulk[case]]))
        expected[0:2] = [25, 2]
        if case == "Wref":
            expected[0], expected[9] = 20, 400
        if case == "Wdt":
            expected[4], expected[9] = 0.16, 400
        if case == "Wphase":
            expected[7], expected[9] = 0.5, 600
        controls = [0, 2, 0] if case == "Xc0" else [5, 2, 0.5 if case == "Wsoft" else 1]
        if list(map(float, args)) != expected + controls:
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
    parser.add_argument("--smoke", action="store_true", help="prueba local de 0,1 µm")
    opt = parser.parse_args()
    dest = opt.dest.resolve()
    args = cases[opt.case].copy()
    if opt.smoke:
        args[9] = "0.1"
        if opt.slurm:
            parser.error("--smoke solo admite ejecución local")
    prepare(dest, args, "run.sh")
    if opt.slurm:
        subprocess.run(["sbatch", "--job-name=mpm-" + opt.case, "run.sh", *args], cwd=dest, check=True)
        return
    subprocess.run(
        [
            opt.compiler,
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fno-math-errno",
            "chip.cpp",
            "-o",
            "chip",
        ],
        cwd=dest,
        check=True,
    )
    with (dest / "run.log").open("w") as log:
        subprocess.run(["./chip", *args], cwd=dest, check=True, stdout=log)
    with (dest / "history.csv").open() as f:
        last = list(csv.DictReader(f))[-1]
    if not math.isclose(float(last["u"]), float(args[9]), abs_tol=1e-8):
        raise RuntimeError("El cálculo terminó antes del avance previsto")
    print(opt.case, last["step"], "pasos,", last["u"], "um")


if __name__ == "__main__":
    main()
