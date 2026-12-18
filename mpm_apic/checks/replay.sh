#!/bin/bash
#SBATCH --partition=short
#SBATCH --job-name=mpm-replay
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -eo pipefail
module purge
module load gcc/13.1.0
sha256sum "$1/chip.cpp" "$1/mat.hpp" replay.cpp
g++ -I"$1" -std=c++17 -O3 -march=native -ffp-contract=off -fno-math-errno -Wall replay.cpp -o replay
./replay "$@"
sha256sum peak.csv
