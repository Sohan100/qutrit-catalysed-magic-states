#!/bin/bash
# Runs swdrive.py every 10 minutes until every sweep point is done (state/ALLDONE). Started on hertz with nohup setsid.
cd @QCAT_ROOT@ && source venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
SW=studies/ORCH/cc/sweep
while [ ! -f $SW/state/ALLDONE ]; do
  nice -n 5 python $SW/swdrive.py >> $SW/swdrive_loop.out 2>&1
  sleep 600
done
echo "loop finished $(date)" >> $SW/swdrive_loop.out
