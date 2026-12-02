#!/bin/bash
# Fault-order copy of R12R code/rcrun.sh (Nov 17): the only change is the engine mode, strat k=$STRAT_K instead of
# direct. Every attempt has exactly STRAT_K pass faults. Same arguments as rcrun.sh.
# R12R chunk runner (RC-aware): private engine (logs LUT3 corrections), abort=0, flagged rows aside (split12), t60t,
# pass stage (C), optional growth into 11x11, all with the RC patches (code/rcpatch.py; no effect on non-RC PIRs).
#   rcrun.sh <pir> <design> <noise> <p> <q> <out dir> <seed> <flip x|none> <shots> <pass|growth>
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
pir=$1; des=$2; noise=$3; p=$4; q=$5; W=$6; seed=$7; flip=${8:-x}; shots=${9:-200000}; upto=${10:-growth}
mkdir -p $W ${W}f; tag=$W/$des.$noise.$p.s$seed
cd $P
if [ ! -f $tag.engine.json ]; then
  $R/engine/protosim_r12 $pir strat k=${STRAT_K:?} shots=$shots seed=$seed abort=0 out=$tag.all.jsonl > $tag.all.engine.json
  python3 $Y/code/split12.py $tag $pir > $tag.split.log && rm -f $tag.all.jsonl
  grep -q 'RTDEC LUT3 95' $pir && python3 $R/code/rcfilter.py $tag $pir >> $tag.split.log
fi
[ -f $tag.jsonl.q$q.npz ] || python3 $R/code/rc_run.py @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $shots layers $q q$q > $tag.t60t.log 2>&1
[ -f $tag.r2iC.npz ] || python3 $R/code/rc_run.py $S/stage.py pass $tag $pir $q $des $noise
if [ "$upto" = growth ]; then
  FL="STACK_FLIP1=$flip"; [ "$flip" = none ] && FL="STACK_FLIP1="
  [ -f ${W}f/$(basename $tag).r2iG.npz ] || timeout 14000 env STACK_GROWTH=off2d STACK_GROWTH_D=11 $FL python3 $R/code/rc_run.py $S/stage.py growth "$tag::${W}f/$(basename $tag)" $pir $q $des $noise p=$p
fi
echo "$(date +%T) rcrun $upto done $W $seed" >> $R/out/rcrun.log
