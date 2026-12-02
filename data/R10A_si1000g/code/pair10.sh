#!/bin/bash
# R10A2 cloud pair test: pair10.sh <design> <all|cp,cd,ca,cb> <shots> <seed>
# engine strat k=2 (exactly two faults per shot, rate weighted) on the rx PIR, or on a PIR whose noise is restricted to
# the given classes (targeted copy-catalyst pairs); decoders always from the full rx PIR; growth without noise.
R=@QCAT_ROOT@/data/R10A_si1000g; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim; R7=@QCAT_ROOT@/data/R7D_design/code
des=$1; cls=$2; shots=$3; seed=$4
nm=$(echo $cls | tr ',' '_'); W=$R/out/pair_${des}_${nm}; mkdir -p $W
pir=$W/${des}rx_SI1000_0.001.pir; tag=$W/${des}rx.SI1000.0.001.s$seed
cd $P
[ -f $pir ] || python3 @QCAT_ROOT@/data/R2I_compact/code/rt_outer.py $R/pir/${des}_SI1000_0.001 $W/${des}rx_SI1000_0.001 > $W/rt.log 2>&1
epir=$pir
if [ "$cls" != all ]; then epir=$W/${des}rxT_SI1000_0.001.pir; [ -f $epir ] || python3 $R/code/pairpir.py $pir $epir $cls > $W/pairpir.log; fi
[ -f $tag.engine.json ] || engine/protosim $epir strat k=2 shots=$shots seed=$seed abort=1 out=$tag.jsonl > $tag.engine.json
[ -f $tag.jsonl.q1.4e-05.npz ] || python3 @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $shots layers 1.4e-05 q1.4e-05 > $tag.t60t.log 2>&1
[ -f $tag.r2iC.npz ] || python3 $S/stage.py pass $tag $pir 1.4e-05 ${des}rx SI1000
[ -f $tag.r2iG.npz ] || python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 R2I_ZERO_NOISE=1 G3BLOCK=4000 $S/stage.py growth $tag $pir 1.4e-05 ${des}rx SI1000 p=0.001
python3 $R7/census_check.py $tag SI1000 > $W/pairs_s$seed.json
cat $W/pairs_s$seed.json
echo "$(date +%T) pairs done $des $cls $seed" >> $R/out/qrun.log
