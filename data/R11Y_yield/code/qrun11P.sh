#!/bin/bash
# R11Y held-out / training chunk of the current design (s10q + flip1-X) with the flagged rows kept aside:
#   qrun11.sh <seed> [shots]   -> $R/out/s10qc_g11/s10qcrx.SI1000.0.001.s<seed>.* (base) and .flag.jsonl, growth in s10qc_g11f
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
seed=$1; shots=${2:-200000}
W=$R/out/${OUTD:-s10qcP_g11}; mkdir -p $W ${W}f
tag=$W/s10qcrx.SI1000.0.001.s$seed; pir=$R/pir/${PIRD:-s10qP2}/s10qcrx_SI1000_0.001.pir
cd $P
if [ ! -f $tag.engine.json ]; then
  engine/protosim $pir direct shots=$shots seed=$seed abort=0 out=$tag.all.jsonl > $tag.all.engine.json
  python3 $R/code/split11.py $tag && rm -f $tag.all.jsonl
fi
[ -f $tag.jsonl.q1.4e-05.npz ] || python3 @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $shots layers 1.4e-05 q1.4e-05 > $tag.t60t.log 2>&1
[ -f $tag.r2iC.npz ] || python3 $S/stage.py pass $tag $pir 1.4e-05 s10qcrx SI1000
[ -f ${W}f/$(basename $tag).r2iG.npz ] || timeout 14000 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$tag::${W}f/$(basename $tag)" $pir 1.4e-05 s10qcrx SI1000 p=0.001
[ -f $tag.jsonl.gz ] || gzip $tag.jsonl
gzip -f $tag.flag.jsonl 2>/dev/null
echo "$(date +%T) done ${OUTD:-s10qcP_g11} $seed" >> $R/out/qrun11.log
