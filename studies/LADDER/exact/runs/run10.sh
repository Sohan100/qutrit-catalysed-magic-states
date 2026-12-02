#!/bin/bash
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact; P=$B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/o7c33_SD6
echo "=== triples 1QT+2QF"
MAXC=300 MAXEX=2 nice -n 10 python3 $X/code/triples_py.py $P 9e-05 $X/runs/f1_o7c33_SD6_0.001.json singles.idx.json singles.jsonl qt16.jsonl t3
bash $X/code/run_points.sh
echo run10 done
