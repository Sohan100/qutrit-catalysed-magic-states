#!/bin/bash
# third queue on the decoder core, after run_dec_all2.sh: exact minimum-weight reference (ILP) on shot subsets of the
# 1e-3 chunks with every practical decoder on the same subsets, then a clean timing run (no pauses) on 1000 shots.
# run_q3.sh <pid to wait for>
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate
while kill -0 $1 2>/dev/null; do sleep 30; done
run() { python $S/code/run_dec.py "$@" 2>&1 | grep -v -i "warn"; }
PR=mosd4,osd0_ms,osd7_ms,osd10_ms,osd20_ms,osd10_ps,osde7_ms,lsd0_ms,lsd10_ms,clu2
for nz in "SD6 0.001 170001 80" "SI1000 0.001 170002 120"; do
  set -- $nz
  run $1 $2 $3 $PR 150 $4
  run $1 $2 $3 ilp 150 $4
  python $S/code/cmp_ref.py s2k.$1.$2.s$3 .sub150_$4 2>&1 | grep -v -i warn
done
for nz in "SD6 0.001 170001" "SI1000 0.001 170002"; do
  set -- $nz
  run $1 $2 $3 $PR 1000 7
done
echo "$(date +%T) run_q3 finished"
