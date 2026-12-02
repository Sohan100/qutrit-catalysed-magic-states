#!/bin/bash
# R11Y screen of PC (+ soft flags) on R10A2's spent held-out seeds (base = R10A2's processed chunks)
R=@QCAT_ROOT@/studies/R11Y_yield; A10=@QCAT_ROOT@/studies/R10A_si1000g/out
for s in "$@"; do
  [ -f $R/out/STOP_scrP ] && break
  B=$A10/s10qc_g11/s10qcrx.SI1000.0.001.s$s; BG=$A10/s10qc_g11f/s10qcrx.SI1000.0.001.s$s
  bash $R/code/cand11.sh $B $BG $R/pir/s10qP2/s10qcrx_SI1000_0.001.pir $R/pir/s10qP2/s10qcrx_SI1000_0.001.pir $s 1.4e-05 SI1000 0.001 SF1 $R/out/scrP x >> $R/out/scrP_run.log 2>&1
done
