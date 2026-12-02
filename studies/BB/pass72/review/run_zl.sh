#!/bin/bash
# Reviewer: Z_L plus control-flip tests (claim 3), one core on glaser.
B=@QCAT_ROOT@
R=$B/studies/BB/pass72/review
E=$B/studies/R12R_rtcorr/engine/protosim_r12
PY=$B/venv/bin/python
export BRK_TMP=$R/tmp
cd $R
for pir in $B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir $B/studies/LADDER/pir/o7c53/o7c53_SD6_0.001.pir \
           $B/studies/R12R_rtcorr/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir $B/studies/BB/pass72/pir/p72_SD6_0.001.pir; do
  n=$(basename $(dirname $pir))_$(basename $pir .pir)
  $PY zl_test.py $E $pir 16 1 > out_zl_$n.txt 2>&1
done
echo done_zl >> $R/run_brk.done
