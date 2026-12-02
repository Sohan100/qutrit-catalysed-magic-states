#!/bin/bash
# verify: strat k=2 over all locations, three designs in sequence, one core (labrun slot on glaser, nice 10)
#   bash code/run_strat.sh <seed0>   (seeds seed0 .. seed0+54 must be in the ledger)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd studies/LADDER/verify
s=$1
seq_csv() { seq -s, $1 $2; }
python3 code/strat2.py o7c33 2 200000 $(seq_csv $s $((s+19))) s2all_o7c33 > runs/s2all_o7c33.log 2>&1
python3 code/strat2.py o5c33_ce 2 200000 $(seq_csv $((s+20)) $((s+39))) s2all_o5c33_ce > runs/s2all_o5c33_ce.log 2>&1
python3 code/strat2.py o5c33 2 200000 $(seq_csv $((s+40)) $((s+54))) s2all_o5c33 > runs/s2all_o5c33.log 2>&1
