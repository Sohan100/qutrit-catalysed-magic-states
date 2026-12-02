#!/bin/bash
# R11Y general chunk runner: engine abort=0, flagged rows kept aside (split12), t60t, pass (C), growth into 11x11.
#   qrunG.sh <pir> <design> <noise> <p> <q> <out dir> <seed> [flip x|none] [shots]
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
pir=$1; des=$2; noise=$3; p=$4; q=$5; W=$6; seed=$7; flip=${8:-x}; shots=${9:-200000}
mkdir -p $W ${W}f; tag=$W/$des.$noise.$p.s$seed
cd $P
if [ ! -f $tag.engine.json ]; then
  engine/protosim $pir direct shots=$shots seed=$seed abort=0 out=$tag.all.jsonl > $tag.all.engine.json
  python3 $R/code/split12.py $tag $pir > $tag.split.log && rm -f $tag.all.jsonl
fi
[ -f $tag.jsonl.q$q.npz ] || python3 @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $shots layers $q q$q > $tag.t60t.log 2>&1
[ -f $tag.r2iC.npz ] || python3 $S/stage.py pass $tag $pir $q $des $noise
FL="STACK_FLIP1=$flip"; [ "$flip" = none ] && FL="STACK_FLIP1="
[ -f ${W}f/$(basename $tag).r2iG.npz ] || timeout 14000 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 $FL $S/stage.py growth "$tag::${W}f/$(basename $tag)" $pir $q $des $noise p=$p
[ -f $tag.jsonl.gz ] || gzip $tag.jsonl
gzip -f $tag.flag.jsonl 2>/dev/null
echo "$(date +%T) qrunG done $W $seed" >> $R/out/qrun11.log
