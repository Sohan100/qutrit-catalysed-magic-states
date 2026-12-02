#!/bin/bash
R=@QCAT_ROOT@/studies/R12R_rtcorr; P=$R/pir/s10qR2/s10qcrx_SI1000_0.001.pir
for x in "cenR2 s0" "prR2 s107414" "ptR2 s107413"; do set -- $x
  bash $R/code/rcgrowchk.sh $P $R/out/$1/s10qcrx.SI1000.0.001.$2 $R/out/${1}g/s10qcrx.SI1000.0.001.$2 > $R/out/${1}_growchk.log 2>&1
done
echo "$(date +%T) growth checks done" >> $R/out/rcrun.log
bash $R/code/rcloop.sh $P s10qcrx SI1000 0.001 1.4e-05 $R/out/h3R2 $R/out/h3R2_hoF x 108002 108004 108006 108008
