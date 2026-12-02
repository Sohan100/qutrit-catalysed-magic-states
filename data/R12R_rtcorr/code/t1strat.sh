#!/bin/bash
# R12R task 1: targeted strat k=2 pairs on s10qP2 (SI1000 1e-3) restricted to a location set, SF0 rows decoded
# (t60s pass level, growth into 11x11 without growth noise).  t1strat.sh <locs file> <shots> <seed> <name>
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
locs=$1; shots=$2; seed=$3; nm=$4
DP=$Y/pir/s10qP2/s10qcrx_SI1000_0.001.pir
W=$R/out/t1/$nm; mkdir -p $W/u $W/uf; U=$W/u/s10qcrx.SI1000.0.001.s$seed
cd $P
[ -f $W/raw.jsonl.gz ] || { engine/protosim $DP strat k=2 shots=$shots seed=$seed abort=0 locs=$locs logf=1 out=$W/raw.jsonl > $W/raw.engine.json && gzip $W/raw.jsonl; }
[ -f $U.flag.jsonl ] || python3 $Y/code/splitj.py $DP $W/raw.jsonl.gz $U.base.jsonl $U.flag.jsonl > $U.split.log
[ -f $U.base.engine.json ] || echo '{"agg":{"shots":'$shots',"counts":{"accepted":0,"completed":0,"aborted":0},"abort_hist":{}}}' > $U.base.engine.json
[ -f $U.added.json ] || python3 $Y/code/mkunion.py $DP $U.base.jsonl $U.flag.jsonl $shots $U SF0 > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $Y/code/t60s.py $DP $U.jsonl $shots $U.added.json $U.t60s.npz > $U.t60s.log 2>&1
[ -f $W/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$U::$W/uf/$(basename $U)" $DP 1.4e-05 s10qcrx SI1000 p=0.001
python3 $Y/code/chkcount.py $U $W/uf/$(basename $U) > $W/check.json
echo "$(date +%T) t1strat done $nm" >> $R/out/t1/log
