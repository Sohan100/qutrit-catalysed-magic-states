#!/bin/bash
# R12R2 task 3: finish the SI1000 1e-3 RC-2 held-out chunks 108002-108005 after the RC-A held-out loops (PIDs $1 $2).
# Interrupted outputs of 108002 (SF rows) and 108003 (growth) are deleted first and recomputed.
R=@QCAT_ROOT@/studies/R12R_rtcorr; P=$R/pir/s10qR2/s10qcrx_SI1000_0.001.pir; side=$3
while kill -0 $1 2>/dev/null || kill -0 $2 2>/dev/null; do sleep 20; done
echo "$(date +%T) task3 $side start" >> $R/out/sd6/log
if [ $side = a ]; then
  rm -f $R/out/h3R2_hoF/u/s10qcrx.SI1000.0.001.s108002.* $R/out/h3R2_hoF/uf/s10qcrx.SI1000.0.001.s108002.*
  bash $R/code/rcloop.sh $P s10qcrx SI1000 0.001 1.4e-05 $R/out/h3R2 $R/out/h3R2_hoF x 108002 108004 > $R/out/h3R2c.log 2>&1
else
  rm -f $R/out/h3R2f/s10qcrx.SI1000.0.001.s108003.*
  bash $R/code/rcloop.sh $P s10qcrx SI1000 0.001 1.4e-05 $R/out/h3R2 $R/out/h3R2_hoF x 108003 108005 > $R/out/h3R2d.log 2>&1
fi
echo "$(date +%T) task3 $side done" >> $R/out/sd6/log
