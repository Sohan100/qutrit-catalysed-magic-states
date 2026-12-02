#!/bin/bash
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact; P=$B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/o7c33_SD6
nice -n 10 python3 $X/code/xl2_sample.py $P singles.idx.json xl2.json 25 66 24 40000 500264 singles.jsonl qt16.jsonl
PRESAMPLED=1 SEEDBASE=500300 nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $X/runs/f1_o7c33_SD6_0.001.json singles.idx.json xl2.json xl2 8 20000 64
echo xl2 done
