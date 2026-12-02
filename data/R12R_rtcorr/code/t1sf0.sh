#!/bin/bash
# R12R task 1, large records: streaming SF0 extraction, t60s on the SF0 rows, growth without growth noise, chkcount.
#   t1sf0.sh <name> <seed> <shots>
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
nm=$1; seed=$2; shots=$3
DP=$Y/pir/s10qP2/s10qcrx_SI1000_0.001.pir
W=$R/out/t1/$nm; mkdir -p $W/u $W/uf; U=$W/u/s10qcrx.SI1000.0.001.s$seed
cd $P
[ -f $U.added.json ] || python3 $R/code/sf0stream.py $DP $W/raw.jsonl.gz $U $shots > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $Y/code/t60s.py $DP $U.jsonl $shots $U.added.json $U.t60s.npz > $U.t60s.log 2>&1
[ -f $W/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$U::$W/uf/$(basename $U)" $DP 1.4e-05 s10qcrx SI1000 p=0.001
python3 $Y/code/chkcount.py $U $W/uf/$(basename $U) > $W/check.json
echo "$(date +%T) t1sf0 done $nm" >> $R/out/t1/log
