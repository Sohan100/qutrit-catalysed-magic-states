#!/bin/bash
# R11Y loop over held-out seeds (sequential, one heavy process at a time)
R=@QCAT_ROOT@/studies/R11Y_yield
for s in "$@"; do
  [ -f $R/out/STOP_loopH ] && break
  bash $R/code/qrun11.sh $s 200000 >> $R/out/loopH.log 2>&1
done
echo "$(date +%T) loopH finished" >> $R/out/qrun11.log
