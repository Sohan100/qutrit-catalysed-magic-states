#!/bin/bash
# Reviewer: production-decoder runs of the bracketed and Z_L sets (A), and the A_4 coefficient scan (B). hertz, nice 19.
B=@QCAT_ROOT@
R=$B/studies/BB/pass72/review
E=$B/studies/R12R_rtcorr/engine/protosim_r12
PY=$B/venv/bin/python
X=$B/studies/LADDER/exact/runs
export BRK_TMP=$R/tmp
cd $R
if [ "$1" = A ]; then
  $PY zl_dec.py $B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir 9e-05 $X/f1_o7c33_SD6_0.001.json 64 1 3 > out_zldec_o7c33_SD6.txt 2>&1
  $PY zl_dec.py $B/studies/LADDER/pir/o7c53/o7c53_SD6_0.001.pir 9e-05 $X/f1_o7c53_SD6_0.001.json 64 1 3 > out_zldec_o7c53_SD6.txt 2>&1
else
  $PY brk_coef.py $E $B/studies/R12R_rtcorr/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir 0.001 > out_coef_s8frx_SD6_0.001.txt 2>&1
  $PY brk_coef.py $E $B/studies/BB/pass72/pir/p72_SD6_0.001.pir 0.001 > out_coef_p72_SD6_0.001.txt 2>&1
fi
echo done_dec $1 >> $R/run_brk.done
