#!/bin/bash
#SBATCH --job-name=mpm-probe
#SBATCH --partition=short
#SBATCH --time=00:40:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
set -eo pipefail
module purge
module load gcc/13.1.0
sha256sum fan.hpp chip.cpp branch.cpp mat.hpp contact.hpp ../W0124/state0030.bin
g++ -DDTMULT=$3 -DPLANES=$1 -DSMEAR=$2 -std=c++17 -O3 -march=native -ffp-contract=off -fno-math-errno -Wall branch.cpp -o branch
./branch ../W0124 30 33 0 10 1 5
sha256sum trace.csv peak.csv
