#!/bin/bash
# single-fault census of the six ladder points, SD6 then SI1000, one process at a time
cd ~/LBL/handoff/qcat && source venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for z in SD6 SI1000; do
  for n in o5c33 o7c33 o9c33 o7c35 o7c53 o7c53_g5; do
    /usr/bin/time -f "$n $z wall %e s, max rss %M kB" python3 studies/LADDER/census/census.py $n $z --samples 8 --refine 64 > studies/LADDER/census/logs/${n}_$z.log 2>&1
    tail -1 studies/LADDER/census/logs/${n}_$z.log
  done
done
