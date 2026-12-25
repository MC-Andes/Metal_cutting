#!/bin/bash
# Prepare isolated sibling directories of W0124. No job submission.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
# Estos controles modifican texto de la versión de 1 mm. Usar siempre esa versión.
rev=c470b96d1bbe01b162f037292d8629b93b96db79
m=$(mktemp -d)
trap 'rm -rf "$m"' EXIT
git -C "$src/../.." archive "$rev" chip.cpp mat.hpp contact.hpp checks/trace.cpp | tar -xf - -C "$m"
dest=$(cd "$1" && pwd)
test -s "$dest/W0124/state0030.bin"
cd "$dest"
mkdir scratch_bulk
p=$dest/scratch_bulk
for family in impulse fan gradient cover;do
  a=$src/$family
  b=$p/$family
  mkdir "$b"
  case "$family" in
    impulse) python3 "$a/branch.py" "$m" "$b";cp "$m"/{contact.hpp,mat.hpp} "$b/";;
    fan|cover) python3 "$a/build.py" "$p/impulse" "$b";cp "$a"/*.hpp "$b/";;
    gradient)
      cp "$p/fan"/{chip.cpp,mat.hpp,contact.hpp,branch.cpp} "$b/"
      (cd "$b";python3 "$a/gradient.py" "$src/fan/fan.hpp")
      python3 - "$b/branch.cpp" <<'PY'
import sys
from pathlib import Path
p=Path(sys.argv[1])
p.write_text(p.read_text().replace("const bool control=false;", "const bool control=false;s.dt*=DTMULT;"))
PY
      ;;
  esac
  while read -r id args;do
    mkdir "$id"
    cp "$b"/* "$a/run.sh" "$id/"
    echo "$args" >"$id/args"
    echo "(cd $id && sbatch run.sh $args)"
  done <"$a/probes"
done
