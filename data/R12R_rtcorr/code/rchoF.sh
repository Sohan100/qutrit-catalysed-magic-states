#!/bin/bash
# R11Y: flagged rows of a finished chunk (qrun11.sh layout) under a soft-flag rule: union, t60s, growth of the added rows.
#   hoF.sh <base dir> <stem> <pir> <q> <noise> <p> <rule> <out dir> [flip: x|none]
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; RR=@QCAT_ROOT@/data/R12R_rtcorr; P=@QCAT_ROOT@/root/home/claude/work/protosim
B=$1; stem=$2; pir=$3; q=$4; noise=$5; p=$6; rule=$7; W=$8; flip=${9:-x}
mkdir -p $W/u $W/uf; U=$W/u/$stem
cd $P
nt=$(python3 -c "import json; print(json.load(open('$B/$stem.engine.json'))['agg']['shots'])")
fl=$B/$stem.flag.jsonl; [ -f $fl ] || fl=$fl.gz
bj=$B/$stem.jsonl; [ -f $bj ] || bj=$bj.gz
[ -f $U.added.json ] || python3 $R/code/mkunion.py $pir $bj $fl $nt $U $rule > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $RR/code/rc_run.py $R/code/t60s.py $pir $U.jsonl $nt $U.added.json $U.t60s.npz $q > $U.t60s.log 2>&1
FL="STACK_FLIP1=$flip"; [ "$flip" = none ] && FL="STACK_FLIP1="
[ -f $W/uf/$stem.r2iG.npz ] || R11Y_SUBSET=$U.added.json timeout 7200 env STACK_GROWTH=off2d STACK_GROWTH_D=11 $FL python3 $RR/code/rc_run.py $S/stage.py growth "$U::$W/uf/$stem" $pir $q ${stem%%.*} $noise p=$p
[ -f $U.jsonl.gz ] || gzip $U.jsonl
echo "$(date +%T) rchoF done $W $stem" >> $RR/out/rcrun.log
