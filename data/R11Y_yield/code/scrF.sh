#!/bin/bash
# R11Y soft-flag screen on R10A2's spent held-out seeds: flagged rows only (the unflagged rows equal R10A2's chunk).
#   scrF.sh <seed> [rule]
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim; A10=@QCAT_ROOT@/data/R10A_si1000g/out/s10qc_g11
seed=$1; rule=${2:-SF1}
W=$R/out/scrF; mkdir -p $W/u $W/uf
tag=$W/s10qcrx.SI1000.0.001.s$seed; U=$W/u/s10qcrx.SI1000.0.001.s$seed; pir=$R/pir/s10qS/s10qcrx_SI1000_0.001.pir
cd $P
if [ ! -f $tag.flag.jsonl.gz ]; then
  engine/protosim $pir direct shots=200000 seed=$seed abort=0 out=$tag.all.jsonl > $tag.all.engine.json
  python3 $R/code/split11.py $tag > $tag.split.log && rm -f $tag.all.jsonl $tag.jsonl && gzip $tag.flag.jsonl
fi
[ -f $U.added.json ] || python3 $R/code/mkunion.py $pir $A10/s10qcrx.SI1000.0.001.s$seed.jsonl.gz $tag.flag.jsonl.gz 200000 $U $rule > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $R/code/t60s.py $pir $U.jsonl 200000 $U.added.json $U.t60s.npz > $U.t60s.log 2>&1
[ -f $W/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$U::$W/uf/$(basename $U)" $pir 1.4e-05 s10qcrx SI1000 p=0.001
[ -f $U.jsonl.gz ] || gzip $U.jsonl
echo "$(date +%T) scrF done $seed" >> $R/out/scrF.log
