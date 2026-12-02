#!/bin/bash
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/six
nice -n 10 python3 $X/code/six.py o7c33 SD6 2 six.json 0.0005 0.001 0.002 0.003
nice -n 10 python3 $X/code/six_min.py six.json six_min.json 500178 128 1024
echo six done
