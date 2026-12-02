#!/bin/bash
# R12R: pass-level screen chunks of a design, one after another.  scrloop.sh <pir> <design> <noise> <p> <q> <dir> <seed> ...
R=@QCAT_ROOT@/data/R12R_rtcorr
pir=$1; des=$2; noise=$3; p=$4; q=$5; W=$6; shift 6
for s in "$@"; do
  [ -f $R/out/STOP_scr ] && exit 0
  bash $R/code/rcrun.sh $pir $des $noise $p $q $W $s x 200000 pass
  (cd @QCAT_ROOT@/root/home/claude/work/protosim && python3 $R/code/rcest.py $pir $W/$des.$noise.$p.s$s > $W/$des.$noise.$p.s$s.rcest.log 2>&1)
done
echo "$(date +%T) scrloop done $W" >> $R/out/rcrun.log
