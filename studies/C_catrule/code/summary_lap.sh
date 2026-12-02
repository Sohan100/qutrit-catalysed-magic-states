#!/bin/bash
# summary over A's held-out chunks processed by my candidate (cap 1e-4)
cd $HOME/mnt/qcat/studies/C_catrule
name=$1; noise=$2; q=$3; shift 3
args=""
for s in "$@"; do
  A=$HOME/mnt/qcat/studies/A_growth3/heldout/$name.$noise.0.001.s$s
  args="$args $A.engine.json,$A.jsonl.q$q.npz,heldout/A_$name.$noise.0.001.s$s.cand.npz"
done
VARIANT=all python3 code/summary2.py $name $noise $args
