#!/bin/bash
# R8S harvest (laptop sandbox).  ./harvest8.sh pool <cand>...   pools finished chunks of out/<cand> into out/pool_<cand>.json
#                                ./harvest8.sh cmp <arm> <base pool> <cand pool>...  (unpaired, R7D compare7.py)
#                                ./harvest8.sh rst <cand> [VWAIT]   restart bookkeeping (R7D restart7.py) -> out/rst_<cand>.json
cd $HOME/mnt/qcat/studies/R8S_sd6
R7=$HOME/mnt/qcat/studies/R7D_design
mode=$1; shift
if [ "$mode" = "pool" ]; then
  for c in "$@"; do
    stems=$(ls out/$c/*.engine.json 2>/dev/null | sed 's/\.engine\.json$//' | while read s; do [ -f "$s.growth.ok" ] && ls $(dirname $s)/points_*$(basename $s | sed 's/.*\.s/s/').json > /dev/null 2>&1 && echo "$s"; done)
    n=$(echo "$stems" | grep -c .)
    [ "$n" = "0" ] && { echo "$c: no finished chunk"; continue; }
    D=15; case $c in *_g11) D=11;; esac
    STACK_GROWTH_D=$D timeout 170 python3 $R7/code/stack7/points.py compact out/pool_$c.json $stems > /dev/null 2>&1 && echo "pooled $c: $n chunks (D=$D)"
  done
elif [ "$mode" = "cmp" ]; then
  arm=$1; shift
  python3 $R7/code/compare7.py "$@" --arms=$arm
elif [ "$mode" = "rst" ]; then
  c=$1; D=15; case $c in *_g11) D=11;; esac
  stems=$(ls out/$c/*.engine.json 2>/dev/null | sed 's/\.engine\.json$//' | while read s; do [ -f "$s.growth.ok" ] && echo "$s"; done)
  STACK_GROWTH_D=$D R7D_VWAIT=${2:-206} timeout 170 python3 $R7/code/restart7.py out/rst_$c.json $stems
fi
