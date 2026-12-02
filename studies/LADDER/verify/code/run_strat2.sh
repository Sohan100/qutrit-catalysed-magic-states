#!/bin/bash
# verify: strat k=2 over all locations for o5c33_ce and o5c33 (rerun after run_strat.sh died on a stale NFS handle)
#   bash code/run_strat2.sh <seed0>   (seeds seed0 .. seed0+34 must be in the ledger)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd studies/LADDER/verify
s=$1
python3 code/strat2.py o5c33_ce 2 200000 $(seq -s, $s $((s+19))) s2all_o5c33_ce > runs/s2all_o5c33_ce.log 2>&1
python3 code/strat2.py o5c33 2 200000 $(seq -s, $((s+20)) $((s+34))) s2all_o5c33 > runs/s2all_o5c33.log 2>&1
python3 code/strat_ana.py o7c33 o5c33_ce o5c33 > runs/strat_ana.log 2>&1
