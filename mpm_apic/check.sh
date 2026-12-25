#!/bin/bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
temp="$(mktemp -d)"
cd "$temp"
echo "Pruebas en $temp"
python3 "$src/tests/casos.py"
for t in validate pgs direct_test bulk_test; do
  "${CXX:-c++}" -std=c++17 -O3 -ffp-contract=off -I"$src" "$src/tests/$t.cpp" -o "$t"
  ./"$t"
done
python3 "$src/run.py" V0125 smoke --smoke --compiler "${CXX:-c++}"
python3 "$src/run.py" W0124 bulk-smoke --smoke --compiler "${CXX:-c++}"
