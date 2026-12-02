#!/bin/bash
# LADDER exact: upper-bound classes (ub_point.py) and mined minimal failures for every design point at p = 1e-3.
#   run_points.sh            (one core; labrun)
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p $X/runs/points && cd $X/runs/points
for spec in o5c33:SD6:9e-05 o9c33:SD6:9e-05 o7c35:SD6:9e-05 o7c53:SD6:9e-05 o7c53_g5:SD6:9e-05 o7c33:SI1000:1.4e-05 o5c33:SI1000:1.4e-05 o9c33:SI1000:1.4e-05 o7c35:SI1000:1.4e-05; do
  IFS=: read n z q <<< "$spec"
  P=$B/studies/LADDER/pir/$n/${n}_${z}_0.001.pir
  O=$B/studies/LADDER/out/${n}_${z}_0.001
  F1=$X/runs/f1_${n}_${z}_0.001.json
  c=$(ls $O/*.jsonl.gz 2>/dev/null | head -1)
  [ -z "$c" ] && { echo "no chunk for $n $z"; continue; }
  [ -f $F1 ] || nice -n 10 python3 $X/code/dec.py fit $P $q $c $F1
  echo "=== ub $n $z"
  [ -f ub_${n}_${z}.json ] || nice -n 10 python3 $X/code/ub_point.py $P $q $F1 ub_${n}_${z}.json 512
  if [ $z = SD6 ]; then
    seeds=$(ls $O/*.jsonl.gz | sed 's/.*\.s\([0-9]*\)\.jsonl.gz/\1/' | head -4 | tr '\n' ' ')
    echo "=== mine $n $z seeds $seeds"
    [ -f mine_${n}_${z}.json ] || nice -n 10 python3 $X/code/mine.py $P $q mine_${n}_${z}.json $seeds
    [ -f min_${n}_${z}.json ] || nice -n 10 python3 $X/code/minimize.py $P $q $F1 mine_${n}_${z}.json min_${n}_${z}.json 30 64
  fi
done
echo points done
