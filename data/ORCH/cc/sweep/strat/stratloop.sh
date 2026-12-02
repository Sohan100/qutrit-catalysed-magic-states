#!/bin/bash
# Fault-order copy of R12R code/rcloop.sh (Nov 17): calls strat/stratrun.sh with ${STRAT_SHOTS:-200000} attempts
# instead of rcrun.sh with 200000. rcest and rchoF.sh (SF rows) are unchanged.
# R12R: held-out or training chunks of a design (RC-aware): rcrun.sh to growth, rcest, SF0/SFp rows of the flagged
# part (rchoF.sh).  rcloop.sh <pir> <design> <noise> <p> <q> <run dir> <hoF dir> <flip> <seed> [<seed> ...]
R=@QCAT_ROOT@/data/R12R_rtcorr
pir=$1; des=$2; noise=$3; p=$4; q=$5; W=$6; H=$7; flip=$8; shift 8
for seed in "$@"; do
  [ -f $R/out/STOP_rcloop ] && exit 0
  bash @QCAT_ROOT@/data/ORCH/cc/sweep/strat/stratrun.sh $pir $des $noise $p $q $W $seed $flip ${STRAT_SHOTS:-200000} growth
  tag=$W/$des.$noise.$p.s$seed
  (cd @QCAT_ROOT@/root/home/claude/work/protosim && [ -f $tag.rcest.npz ] || python3 $R/code/rcest.py $pir $tag > $tag.rcest.log 2>&1)
  bash $R/code/rchoF.sh $W $des.$noise.$p.s$seed $pir $q $noise $p SFp $H $flip
done
echo "$(date +%T) rcloop finished $W $*" >> $R/out/rcrun.log
