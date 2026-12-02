#!/bin/bash
# R12R2 core A after the SD6 5e-4 held-out loop a (PID $1): SD6 1e-3 checks of s8fP2I_0.001, then held-out 110501-110508
R=@QCAT_ROOT@/studies/R12R_rtcorr; P1=$R/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir
while kill -0 $1 2>/dev/null; do sleep 20; done
echo "$(date +%T) afterA start" >> $R/out/sd6/log
bash $R/code/sd6chk.sh $P1 $R/out/sd6/cen1e3 single 0 0 - 0.001 9e-05 > $R/out/sd6/cen1e3.log 2>&1
bash $R/code/sd6chk.sh $P1 $R/out/sd6/pt1e3 strat 300000 111022 $R/out/sd6/locsCC_s8f_1e3.txt 0.001 9e-05 > $R/out/sd6/pt1e3.log 2>&1
bash $R/code/t1sd6.sh $P1 $R/out/sd6/locsSC_1e3.txt 3000000 111023 SC1e3 0.001 9e-05 > $R/out/sd6/SC1e3.log 2>&1
bash $R/code/rcloop.sh $P1 s8frx SD6 0.001 9e-05 $R/out/sd6/ho1e3 $R/out/sd6/ho1e3_hoF none 110501 110502 110503 110504 110505 110506 110507 110508 > $R/out/sd6/ho1e3a.log 2>&1
echo "$(date +%T) afterA done" >> $R/out/sd6/log
