#!/bin/bash
# R11Y slot B after loopP2's 104002: SD6 5e-4 candidate (PI + PC), SI1000 5e-4 candidate (PC), SF0 rows of all runs
R=@QCAT_ROOT@/studies/R11Y_yield
P1=$R/pir/s10qP2/s10qcrx_SI1000_0.001.pir; P5=$R/pir/s10qP2_5/s10qrx_SI1000_0.0005.pir; PS=$R/pir/s8fP2I/s8frx_SD6_0.0005.pir
# C with MAX_RESID=1 on two of R10A2's spent chunks (screen)
A10=@QCAT_ROOT@/studies/R10A_si1000g/out/s10qc_g11
for s in 101101 101102; do bash $R/code/ctest.sh $A10/s10qcrx.SI1000.0.001.s$s $R/out/ctest $R/pir/s10qS/s10qcrx_SI1000_0.001.pir 1.4e-05 SI1000 0.001 x >> $R/out/ctest.log 2>&1; done
for s in 105501 105502 105503 105504 105505 105506 105507 105508; do
  [ -f $R/out/STOP_slotB ] && exit 0
  bash $R/code/qrunG.sh $PS s8frx SD6 0.0005 2.1e-05 $R/out/s8fC_g11 $s none >> $R/out/slotB.log 2>&1
done
bash $R/code/hoFall.sh $R/out/s8fC_g11 $PS 2.1e-05 SD6 0.0005 $R/out/hoF_s8fC none
bash $R/code/checksS.sh > $R/out/checksS.log 2>&1
bash $R/code/hoFall.sh $R/out/s10qcP_g11 $P1 1.4e-05 SI1000 0.001 $R/out/hoF_P x
for s in 106501 106502 106503 106504 106505 106506; do
  [ -f $R/out/STOP_slotB ] && exit 0
  bash $R/code/qrunG.sh $P5 s10qrx SI1000 0.0005 7e-06 $R/out/s10qP5_g11 $s x >> $R/out/slotB.log 2>&1
done
bash $R/code/hoFall.sh $R/out/s10qP5_g11 $P5 7e-06 SI1000 0.0005 $R/out/hoF_P5 x
bash $R/code/hoFall.sh $R/out/s10qcP_g11 $P1 1.4e-05 SI1000 0.001 $R/out/hoF_P x
echo "$(date +%T) slotB finished" >> $R/out/qrun11.log
