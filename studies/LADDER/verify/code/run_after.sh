#!/bin/bash
# verify: runs after the strat job (one core in total): waits until no strat2.py of ours runs on this node
#   bash code/run_after.sh <seed_rules> <seed_xl>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd studies/LADDER/verify
while pgrep -u $(id -u) -f "code/strat2.py" > /dev/null || pgrep -u $(id -u) -f "code/run_strat.sh" > /dev/null; do sleep 60; done
python3 code/rules_test.py 20000 8 12 $1 > runs/rules_test_s$1.log 2>&1
python3 code/xl.py o7c33 25 76 16000 16 $2 > runs/xl_o7c33_25_76_s$2.log 2>&1
