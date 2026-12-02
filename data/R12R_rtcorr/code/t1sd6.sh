#!/bin/bash
# R12R2: targeted strat k=2 pairs on an SD6 s8f-family PIR restricted to a location set, SF0 rows decoded (t60s pass
# level, growth into 11x11 without growth noise).  t1sd6.sh <pir> <locs file> <shots> <seed> <name> [p 0.0005] [q 2.1e-05]
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
DP=$1; locs=$2; shots=$3; seed=$4; nm=$5; p=${6:-0.0005}; q=${7:-2.1e-05}
W=$R/out/sd6/$nm; mkdir -p $W/u $W/uf; U=$W/u/s8frx.SD6.$p.s$seed
cd $P
[ -f $W/raw.jsonl.gz ] || { engine/protosim $DP strat k=2 shots=$shots seed=$seed abort=0 locs=$locs logf=1 out=$W/raw.jsonl > $W/raw.engine.json && gzip $W/raw.jsonl; }
[ -f $U.added.json ] || python3 $R/code/sf0stream.py $DP $W/raw.jsonl.gz $U $shots > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $Y/code/t60s.py $DP $U.jsonl $shots $U.added.json $U.t60s.npz $q > $U.t60s.log 2>&1
[ -f $W/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1= $S/stage.py growth "$U::$W/uf/$(basename $U)" $DP $q s8frx SD6 p=$p
python3 $Y/code/chkcount.py $U $W/uf/$(basename $U) > $W/check.json
echo "$(date +%T) t1sd6 done $nm" >> $R/out/sd6/log
