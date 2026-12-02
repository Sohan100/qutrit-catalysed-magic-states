#!/bin/bash
# R10A2 cloud chunk (like a worker chunk job): qrun.sh <design> <seed> <shots> [growth: none|base|p1]
# writes $R/out/<design>_g11/<design>rx.SI1000.0.001.s<seed>.*  (training seeds 102001-102999 for screens)
R=@QCAT_ROOT@/data/R10A_si1000g; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
des=$1; seed=$2; shots=$3; gr=${4:-none}
W=$R/out/${des}_g11; pd=$W/pir_s$seed; mkdir -p $pd
tag=$W/${des}rx.SI1000.0.001.s$seed; pir=$pd/${des}rx_SI1000_0.001.pir
cd $P
[ -f $pir ] || python3 @QCAT_ROOT@/data/R2I_compact/code/rt_outer.py $R/pir/${des}_SI1000_0.001 $pd/${des}rx_SI1000_0.001 > $pd/rt.log 2>&1
[ -f $tag.engine.json ] || engine/protosim $pir direct shots=$shots seed=$seed abort=1 out=$tag.jsonl > $tag.engine.json
[ -f $tag.jsonl.q1.4e-05.npz ] || python3 @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $shots layers 1.4e-05 q1.4e-05 > $tag.t60t.log 2>&1
[ -f $tag.r2iC.npz ] || python3 $S/stage.py pass $tag $pir 1.4e-05 ${des}rx SI1000
if [ "$gr" = base ]; then python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 $S/stage.py growth $tag $pir 1.4e-05 ${des}rx SI1000 p=0.001; fi
if [ "$gr" = fx ]; then mkdir -p ${W}f; python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$tag::${W}f/$(basename $tag)" $pir 1.4e-05 ${des}rx SI1000 p=0.001; fi
if [ "$gr" = p1 ]; then mkdir -p ${W}p1; python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 'STACK_GROWTH_KW={"pre_rounds":1}' $S/stage.py growth "$tag::${W}p1/$(basename $tag)" $pir 1.4e-05 ${des}rx SI1000 p=0.001; fi
[ -f $tag.jsonl.gz ] || gzip $tag.jsonl
echo "$(date +%T) done $des $seed $gr" >> $R/out/qrun.log
