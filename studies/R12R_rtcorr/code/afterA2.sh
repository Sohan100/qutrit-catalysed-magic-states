#!/bin/bash
# R12R2 core A after afterA.sh (PID $1): RC-A held-out 110031-110045
R=@QCAT_ROOT@/studies/R12R_rtcorr; PA=$R/pir/s8fP2IRA/s8frx_SD6_0.0005.pir
while kill -0 $1 2>/dev/null; do sleep 20; done
echo "$(date +%T) afterA2 start" >> $R/out/sd6/log
bash $R/code/rcloop.sh $PA s8frx SD6 0.0005 2.1e-05 $R/out/sd6/hoRA $R/out/sd6/hoRA_hoF none $(seq 110031 110045) > $R/out/sd6/hoRAa.log 2>&1
echo "$(date +%T) afterA2 done" >> $R/out/sd6/log
