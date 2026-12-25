"""Prepara un cálculo largo o una prueba de un solo cambio. Con --slurm también lo envía."""

import argparse
from pathlib import Path
import math
import subprocess
import run


def manifests():
    """Cada continuación debe conservar los datos físicos de su punto de partida."""
    baseline = run.check_inputs()
    cases = {}
    standard = ("extensions", "developed", "transient")
    with_mode = ("lot", "stability", "repeats", "release", "full_exit")
    for name in standard + with_mode:
        for line in (run.ROOT / "casos" / (name + ".txt")).read_text().splitlines():
            case, *a = line.split()
            card = a.pop(0) if name in with_mode else "proxy"
            if case in baseline or card not in ("proxy", "T9", "free") or len(a) not in (21, 24):
                raise ValueError(line)
            x = list(map(float, a[:20]))
            if (
                not all(map(math.isfinite, x))
                or x[:3] != [25, 2, 1]
                or x[5:7] != [0.5, 0]
                or x[8] != 10
                or x[10] != 30
            ):
                raise ValueError(line)
            # Las pruebas de fricción H usan el único ensayo con espesor medido.
            parent = "W0125" if case.startswith("H") else "W0124"
            if case[-4:] in ("0123", "0124", "0125"):
                parent = "W" + case[-4:]
            if x[11:18] != list(map(float, baseline[parent][11:])) or x[18] not in (1500, 2500):
                raise ValueError(line)
            # El índice 19 indica la imagen guardada. Cero empieza desde el reposo.
            if x[19]:
                old = a[20][3:]
                if a[20] != "../" + old or old not in baseline or card not in ("proxy", "free"):
                    raise ValueError(line)
                if any(float(a[i]) != float(baseline[old][i]) for i in range(18) if i != 9):
                    raise ValueError(line)
            elif a[20] != "-":
                raise ValueError(line)
            baseline[case] = a
            cases[case] = (a, card)
    return cases


def main():
    cases = manifests()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case", choices=cases)
    ap.add_argument("root", type=Path)
    ap.add_argument("--slurm", action="store_true")
    args = ap.parse_args()
    params, card = cases[args.case]
    dest = args.root.resolve() / args.case
    if int(params[19]):
        src = dest.parent / params[20][3:]
        stem = f"{int(params[19]):04d}"
        for f in ["inputs", "estados.sha256", "state" + stem + ".bin", "s" + stem + ".csv"]:
            if not (src / f).is_file():
                raise FileNotFoundError(src / f)
    run.prepare(dest, params, "extend.sh")
    (dest / "material").write_text(card + "\n")
    print(dest)
    if args.slurm:
        subprocess.run(["sbatch", "--job-name", "mpm-" + args.case, "extend.sh"], cwd=dest, check=True)


if __name__ == "__main__":
    main()
