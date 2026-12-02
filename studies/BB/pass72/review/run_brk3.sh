#!/bin/bash
# Reviewer: SI1000 bracket tests after the CZ/H fix (SI1000 circuits compile CX to H CZ H).
# usage: bash run_brk3.sh A|B
B=@QCAT_ROOT@
R=$B/studies/BB/pass72/review
E=$B/studies/R12R_rtcorr/engine/protosim_r12
PY=$B/venv/bin/python
export BRK_TMP=$R/tmp
cd $R
if [ "$1" = A ]; then
  for pir in $B/studies/R12R_rtcorr/pir/s10qR25/s10qrx_SI1000_0.0005.pir \
             $B/studies/R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.pir; do
    n=$(basename $(dirname $pir))_$(basename $pir .pir)
    $PY brk.py $E $pir 16 all 3 > out_brk_$n.txt 2>&1
  done
else
  pir=$B/studies/BB/pass72/pir/p72_SI1000_0.001.pir
  $PY brk.py $E $pir 16 all 3 > out_brk_pir_p72_SI1000_0.001.txt 2>&1
  pir=$B/studies/LADDER/pir/o7c33/o7c33_SI1000_0.001.pir
  [ -f $pir ] && $PY brk.py $E $pir 16 all 3 > out_brk_o7c33_o7c33_SI1000_0.001.txt 2>&1
fi
echo done3 $1 >> $R/run_brk.done
