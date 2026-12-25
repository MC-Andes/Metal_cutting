"""Une dos tramos si coinciden en la imagen de reinicio. Conserva los originales."""

from pathlib import Path
import argparse
import hashlib
import shutil


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def join(source, branch, dest):
    args = (branch / "inputs").read_text().split()
    assert len(args) in (21, 24)
    frame = int(args[19])
    old = (source / "inputs").read_text().split()
    assert len(old) >= 18 and frame > 0
    assert all(float(old[k]) == float(args[k]) for k in range(18) if k != 9)
    for folder in (source, branch):
        if (folder / "sha256").exists():
            for line in (folder / "sha256").read_text().splitlines():
                sha, name = line.split()
                if name.endswith(".csv") or name == "inputs":
                    assert fingerprint(folder / name) == sha, name
    # El último estado del primer tramo debe coincidir con el primero del segundo.
    key = f"s{frame:04d}.csv"
    assert fingerprint(source / key) == fingerprint(branch / key)
    assert abs(float(old[9]) - frame * float(old[8])) < 1e-8
    dest.mkdir(exist_ok=False, parents=True)
    shutil.copy2(branch / "inputs", dest / "inputs")
    for name in ("history.csv", "frames.csv"):
        a = (source / name).read_text().splitlines()
        if float(old[9]) > frame * float(args[8]):
            a = a[:1] + [r for r in a[1:] if float(r.split(",")[2]) <= frame * float(args[8]) + 1e-7]
        b = (branch / name).read_text().splitlines()
        assert a[0] == b[0]
        if name == "frames.csv":
            assert int(a[-1].split(",")[0]) == int(b[1].split(",")[0]) == frame
            b = b[1:]
        else:
            assert int(b[1].split(",")[0]) > int(a[-1].split(",")[0])
        (dest / name).write_text("\n".join(a + b[1:]) + "\n")
    for j in range(round(float(args[9]) / float(args[8])) + 1):
        name = f"s{j:04d}.csv"
        path = (source if j <= frame else branch) / name
        (dest / name).symlink_to(path.resolve(strict=True))
    for name in ("trace.csv", "waves.csv", "material"):
        if (branch / name).exists():
            shutil.copy2(branch / name, dest / name)
    for p in branch.glob("slurm*.out"):
        shutil.copy2(p, dest / p.name)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for p in ("source", "branch", "dest"):
        ap.add_argument(p, type=Path)
    args = ap.parse_args()
    join(args.source, args.branch, args.dest)
