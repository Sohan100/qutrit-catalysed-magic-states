#!/bin/bash
# R12R: RC-2 checks in sequence on one core: census, random pairs (pass level)
R=@QCAT_ROOT@/studies/R12R_rtcorr
bash $R/code/rccensus.sh $R/pir/s10qR2/s10qcrx_SI1000_0.001.pir $R/out/cenR2 > $R/out/cenR2.log 2>&1
NOGROW=1 bash $R/code/rcpairs2.sh $R/pir/s10qR2/s10qcrx_SI1000_0.001.pir $R/out/prR2 300000 107414 > $R/out/prR2.log 2>&1
echo "$(date +%T) rc2seq done" >> $R/out/rcrun.log
