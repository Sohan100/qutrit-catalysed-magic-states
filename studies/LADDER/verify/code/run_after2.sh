#!/bin/bash
# verify: rare-path probe after the strat rerun (one core in total)
#   bash code/run_after2.sh <seed>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd studies/LADDER/verify
while pgrep -u $(id -u) -f "code/run_strat2.sh" > /dev/null || pgrep -u $(id -u) -f "code/strat" > /dev/null; do sleep 60; done
python3 code/rare.py o7c33 4096 $1 > runs/rare_o7c33_s$1.log 2>&1
