#!/bin/bash
# two-fault (strat k=2) estimate of the second-order yield coefficient, one process at a time
cd ~/LBL/handoff/qcat && source venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for z in SD6 SI1000; do
  N=2000000; [ $z == SI1000 ] && N=1000000
  for n in o5c33 o7c33 o9c33 o7c35 o7c53 o7c53_g5; do
    python3 studies/LADDER/census/strat2.py $n $z --shots $N --seed 7 > studies/LADDER/census/logs/${n}_$z.strat2.log 2>&1
    head -1 studies/LADDER/census/logs/${n}_$z.strat2.log | grep -v analyzer; sed -n 2p studies/LADDER/census/logs/${n}_$z.strat2.log
  done
done
