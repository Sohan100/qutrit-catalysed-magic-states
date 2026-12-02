#!/bin/bash
# Reviewer: SI1000 bracket tests (after the orig-tick fix) and the failing random pairs of pass72, traced.
# usage: bash run_brk2.sh A|B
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
  $PY trace_sets.py $E $B/studies/BB/pass72/pir/p72_SD6_0.001.pir 8 \
     pairA=@18201:1,0+@26612:1,0 pairB=@26072:1,0,0,1+@8493:1,0 pairC=@19232:1,1+@10333:1,1 \
     > out_pairs_SD6.txt 2>&1
  $PY trace_sets.py $E $pir 8 \
     pairD=@66571:1,0+@4039:1,1 pairE=@40388:0,1+@35016:1,0 E_Xonly=@35016:1,0 E_Zonly=@40388:0,1 \
     > out_pairs_SI1000.txt 2>&1
fi
echo done2 $1 >> $R/run_brk.done
