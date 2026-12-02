#!/bin/bash
# wait for the running o9c33 SD6 two-fault run (pid given on hertz), then the stratified checks and the remaining
# SD6 two-fault runs, one process at a time
cd ~/LBL/handoff/qcat && source venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
while kill -0 $1 2>/dev/null; do sleep 10; done
L=studies/LADDER/census/logs
python3 studies/LADDER/census/stratk.py o7c33 SD6 --kmax 26 --shots 200000 > $L/o7c33_SD6.stratk.log 2>&1; grep '^p ' $L/o7c33_SD6.stratk.log
python3 studies/LADDER/census/stratk.py o5c33 SD6 --kmax 20 --shots 200000 > $L/o5c33_SD6.stratk.log 2>&1; grep '^p ' $L/o5c33_SD6.stratk.log
for n in o7c35 o7c53 o7c53_g5; do
  python3 studies/LADDER/census/strat2.py $n SD6 --shots 2000000 --seed 7 > $L/${n}_SD6.strat2.log 2>&1; sed -n 2p $L/${n}_SD6.strat2.log
done
