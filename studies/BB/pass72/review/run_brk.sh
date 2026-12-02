#!/bin/bash
# Reviewer: bracketed-flip trace tests on every relevant PIR. Two background workers on hertz (nice 19).
# usage: bash run_brk.sh A|B
B=@QCAT_ROOT@
R=$B/studies/BB/pass72/review
E=$B/studies/R12R_rtcorr/engine/protosim_r12
PY=$B/venv/bin/python
export BRK_TMP=$R/tmp
cd $R
if [ "$1" = A ]; then
  for pir in $B/studies/R12R_rtcorr/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir \
             $B/studies/R12R_rtcorr/pir/s8fP2IRA/s8frx_SD6_0.0005.pir \
             $B/studies/R12R_rtcorr/pir/s10qR25/s10qrx_SI1000_0.0005.pir \
             $B/studies/R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.pir; do
    n=$(basename $(dirname $pir))_$(basename $pir .pir)
    $PY brk.py $E $pir 16 all 3 > out_brk_$n.txt 2>&1
  done
else
  for pir in $B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir \
             $B/studies/LADDER/pir/o7c53/o7c53_SD6_0.001.pir \
             $B/studies/BB/pass72/pir/p72_SD6_0.001.pir \
             $B/studies/BB/pass72/pir/p72_SI1000_0.001.pir; do
    n=$(basename $(dirname $pir))_$(basename $pir .pir)
    $PY brk.py $E $pir 16 all 3 > out_brk_$n.txt 2>&1
  done
fi
echo done $1 >> $R/run_brk.done
