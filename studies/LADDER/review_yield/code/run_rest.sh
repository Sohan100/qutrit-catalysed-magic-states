#!/bin/bash
# Checks 2b, 3 and 4 of the yield review, one process at a time, nice 10 through labrun
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd @QCAT_ROOT@ && source venv/bin/activate
python3 studies/LADDER/code/ana.py --json @QCAT_ROOT@/studies/LADDER/review_yield/ana.json > @QCAT_ROOT@/studies/LADDER/review_yield/logs/ana.log 2>&1
python3 @QCAT_ROOT@/studies/LADDER/review_yield/code/redecode.py o7c33 SD6 2000 20261025 @QCAT_ROOT@/studies/LADDER/out/o7c33_SD6_0.001/o7c33_SD6_0.001.s200002.jsonl.gz
python3 @QCAT_ROOT@/studies/LADDER/review_yield/code/rerun_single.py o7c33 SD6 8 300052
