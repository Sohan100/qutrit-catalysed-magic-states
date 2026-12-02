#!/bin/bash
# R10A2 cloud single-fault census (as mkjobs10b census): cen10.sh <design> [<growth KW json>] [<suffix>]
R=@QCAT_ROOT@/data/R10A_si1000g; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim; R7=@QCAT_ROOT@/data/R7D_design/code
des=$1; kw=${2:-}; suf=${3:-}
W=$R/out/cen_${des}${suf}; mkdir -p $W; tag=$W/${des}rx.SI1000.0.001.s0; pir=$W/${des}rx_SI1000_0.001.pir
cd $P
[ -f $pir ] || python3 @QCAT_ROOT@/data/R2I_compact/code/rt_outer.py $R/pir/${des}_SI1000_0.001 $W/${des}rx_SI1000_0.001 > $W/rt.log 2>&1
[ -f $W/single.json ] || engine/protosim $pir single samples=2 dump=1 out=$W/raw.jsonl > $W/single.json
[ -f $tag.engine.json ] || python3 $R7/conv_single.py $W/raw.jsonl $tag
rows=$(python3 -c "import json; print(json.load(open('$tag.engine.json'))['agg']['shots'])")
[ -f $tag.jsonl.q1.4e-05.npz ] || python3 @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $rows layers 1.4e-05 q1.4e-05 > $tag.t60t.log 2>&1
[ -f $tag.r2iC.npz ] || python3 $S/stage.py pass $tag $pir 1.4e-05 ${des}rx SI1000
if [ -n "$kw" ]; then KW="STACK_GROWTH_KW=$kw"; else KW="STACK_GROWTH_KW="; fi
[ -f $tag.r2iG.npz ] || python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 "$KW" R2I_ZERO_NOISE=1 G3BLOCK=4000 $S/stage.py growth $tag $pir 1.4e-05 ${des}rx SI1000 p=0.001
python3 $R7/census_check.py $tag SI1000 > $W/census.json
cat $W/census.json
echo "$(date +%T) census done $des$suf" >> $R/out/qrun.log
