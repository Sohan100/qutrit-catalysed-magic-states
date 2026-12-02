#!/bin/bash
# R7D harvest (laptop sandbox).  ./harvest7.sh pool <cand>...   pools finished chunks of out/<cand> into out/pool_<cand>.json
#                                ./harvest7.sh cmp <arm> <cand>... compare pools with the campaign baseline (unpaired)
cd $HOME/mnt/qcat/studies/R7D_design
mode=$1; shift
if [ "$mode" = "pool" ]; then
  for c in "$@"; do
    stems=$(ls out/$c/*.engine.json 2>/dev/null | sed 's/\.engine\.json$//' | while read s; do [ -f "$s.growth.ok" ] && ls $(dirname $s)/points_*$(basename $s | sed 's/.*\.s/s/').json > /dev/null 2>&1 && echo "$s"; done)
    n=$(echo "$stems" | grep -c .)
    [ "$n" = "0" ] && { echo "$c: no finished chunk"; continue; }
    D=15; case $c in g11_*|*_g11) D=11;; esac
    STACK_GROWTH_D=$D timeout 170 python3 code/stack7/points.py compact out/pool_$c.json $stems > /dev/null 2>&1 && echo "pooled $c: $n chunks (D=$D)"
  done
elif [ "$mode" = "cmp" ]; then
  arm=$1; shift
  base=out/base_dev17l.json
  case $1 in *22*|*d22*) base=out/base_dev22q.json;; esac
  files=""; for c in "$@"; do files="$files out/pool_$c.json"; done
  python3 code/compare7.py $base $files --arms=$arm
fi
