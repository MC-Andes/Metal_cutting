#!/bin/bash
#SBATCH --partition=short
#SBATCH --time=00:45:00
#SBATCH --job-name=mpm-trace
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
set -eo pipefail
module purge
module load gcc/13.1.0
legacy=()
if [ "$2" = 'historical' ];then legacy=(-DHISTORIC);fi
sha256sum trace.cpp "$1/chip.cpp" "$1/mat.hpp" "$1/state0030.bin"
g++ -I"$1" "${legacy[@]}" -std=c++17 -march=native -O3 -fno-math-errno -ffp-contract=off -Wall trace.cpp -o trace
./trace "$1" 30 33
sha256sum trace.csv peak.csv
