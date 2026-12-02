#!/bin/bash
# after phase 2: the lambda-pair diagnostic on o7c33 SD6, then the final aggregation, one process at a time
cd ~/LBL/handoff/qcat && source venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
until grep -q 'exit=' ~/phys-lab-jobs/20261024-235541-*.out; do sleep 10; done
L=studies/LADDER/census/logs
python3 studies/LADDER/census/diag_pairs.py o7c33 SD6 --shots 400000 > $L/o7c33_SD6.diag.log 2>&1
python3 studies/LADDER/census/aggregate.py > $L/aggregate.log 2>&1
echo phase3 done
