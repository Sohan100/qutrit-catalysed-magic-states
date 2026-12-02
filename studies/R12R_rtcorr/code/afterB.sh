#!/bin/bash
# R12R2 core B after the SD6 5e-4 held-out loop b (PID $1): SD6 1e-3 held-out 110509-110516, s10q-SD6 screen, RC-2 1e-3 screen
R=@QCAT_ROOT@/studies/R12R_rtcorr; P1=$R/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir
while kill -0 $1 2>/dev/null; do sleep 20; done
echo "$(date +%T) afterB start" >> $R/out/sd6/log
bash $R/code/rcloop.sh $P1 s8frx SD6 0.001 9e-05 $R/out/sd6/ho1e3 $R/out/sd6/ho1e3_hoF none 110509 110510 110511 110512 110513 110514 110515 110516 > $R/out/sd6/ho1e3b.log 2>&1
bash $R/code/rcloop.sh $R/pir/s10qP2_SD6/s10qrx_SD6_0.0005.pir s10qrx SD6 0.0005 2.1e-05 $R/out/sd6/trS10 $R/out/sd6/trS10_hoF x 111101 > $R/out/sd6/trS10.log 2>&1
bash $R/code/rcloop.sh $R/pir/s8fP2IR2_0.001/s8frx_SD6_0.001.pir s8frx SD6 0.001 9e-05 $R/out/sd6/trR2_1e3 $R/out/sd6/trR2_1e3_hoF none 109501 109502 109503 > $R/out/sd6/trR2_1e3.log 2>&1
echo "$(date +%T) afterB done" >> $R/out/sd6/log
