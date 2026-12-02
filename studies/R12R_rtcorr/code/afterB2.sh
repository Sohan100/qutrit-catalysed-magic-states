#!/bin/bash
# R12R2 core B after the SD6 1e-3 held-out loop b (rcloop PID $1): RC-A random pairs, s10q-SD6 screen, RC-A held-out
# 110046-110060 (round-2 candidate: RC-A + PIG0 + SF0 cap 53 + one-check RC cap 33 dB)
R=@QCAT_ROOT@/studies/R12R_rtcorr; PA=$R/pir/s8fP2IRA/s8frx_SD6_0.0005.pir
while kill -0 $1 2>/dev/null; do sleep 20; done
echo "$(date +%T) afterB2 start" >> $R/out/sd6/log
bash $R/code/sd6chk.sh $PA $R/out/sd6/prRA strat 300000 111014 - > $R/out/sd6/prRA.log 2>&1
bash $R/code/rcloop.sh $R/pir/s10qP2_SD6/s10qrx_SD6_0.0005.pir s10qrx SD6 0.0005 2.1e-05 $R/out/sd6/trS10 $R/out/sd6/trS10_hoF x 111101 > $R/out/sd6/trS10.log 2>&1
bash $R/code/rcloop.sh $PA s8frx SD6 0.0005 2.1e-05 $R/out/sd6/hoRA $R/out/sd6/hoRA_hoF none $(seq 110046 110060) > $R/out/sd6/hoRAb.log 2>&1
echo "$(date +%T) afterB2 done" >> $R/out/sd6/log
