#!/bin/bash
#SBATCH --job-name=mpm-chip
#SBATCH --partition=short
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --no-requeue
set -eo pipefail
module purge
module load gcc/13.1.0
date -u; hostname
sha256sum chip.cpp mat.hpp contact.hpp waves.hpp restart.hpp
g++ -std=c++17 -march=native -O3 -fno-math-errno -ffp-contract=off -Wall chip.cpp -o chip
echo "$@" > inputs
time ./chip "$@"
sha256sum state*.bin > estados.sha256
date -u
