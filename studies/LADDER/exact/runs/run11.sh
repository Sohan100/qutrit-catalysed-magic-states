#!/bin/bash
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact; P=$B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/points
for spec in o7c33:SI1000:1.4e-05 o5c33:SI1000:1.4e-05 o9c33:SI1000:1.4e-05 o7c35:SI1000:1.4e-05; do
  IFS=: read n z q <<< "$spec"
  echo "=== ub $n $z"
  rm -f ub_${n}_${z}.json
  nice -n 10 python3 $X/code/ub_point.py $B/studies/LADDER/pir/$n/${n}_${z}_0.001.pir $q $X/runs/f1_${n}_${z}_0.001.json ub_${n}_${z}.json 512
done
cd $X/runs/o7c33_SD6
echo "=== triples N1 shape"
MAXEX=2 nice -n 10 python3 $X/code/triples_py.py $P 9e-05 $X/runs/f1_o7c33_SD6_0.001.json singles.idx.json singles.jsonl qt16.jsonl t3
echo "=== stim distance"
nice -n 10 python3 $X/code/stimdist.py $P 9e-05 stimdist.json
echo run11 done
