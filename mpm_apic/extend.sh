#!/bin/bash
#SBATCH --job-name=apic-extend
#SBATCH --partition=short
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --no-requeue
set -eo pipefail
module purge
module load gcc/13.1.0
date -u;hostname
sha256sum waves.hpp chip.cpp contact.hpp mat.hpp restart.hpp
read -ra args <inputs
if (( ${#args[@]}!=21 && ${#args[@]}!=24 ));then exit 2;fi
if (( args[19]>0 ));then
 manifest=estados.sha256
 if [[ -s origin.sha256 ]];then manifest="$PWD/origin.sha256";fi
 (cd "${args[20]}" && grep "  state$(printf '%04d' "${args[19]}").bin$" "$manifest"|sha256sum -c -)
fi
flags=()
if [[ -f material ]];then
 case "$(cat material)" in
  T9) flags=(-DCK45_T9);;
  free) flags=(-DFREE_END);;
  proxy) ;;
  *) exit 2;;
 esac
fi
echo "optional flags ${flags[*]}"
g++ "${flags[@]}" -std=c++17 -O3 -march=native -ffp-contract=off -fno-math-errno -Wall chip.cpp -o chip
time ./chip "${args[@]}"
sha256sum state*.bin >estados.sha256
sha256sum *.csv inputs > sha256
date -u
