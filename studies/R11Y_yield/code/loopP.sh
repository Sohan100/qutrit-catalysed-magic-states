#!/bin/bash
# R11Y loop over held-out seeds, PC design (s10qP2), one heavy process at a time; stop file out/STOP_<name>
R=@QCAT_ROOT@/studies/R11Y_yield; name=$1; shift
for s in "$@"; do
  [ -f $R/out/STOP_$name ] && break
  bash $R/code/qrun11P.sh $s 200000 >> $R/out/$name.log 2>&1
done
echo "$(date +%T) $name finished" >> $R/out/qrun11.log
