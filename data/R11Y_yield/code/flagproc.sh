#!/bin/bash
# R11Y soft-flag check on a census or pair-test record: union of its unflagged rows and the SF1-added flagged rows,
# pass-level decoding of the added rows (t60s) and their growth without growth noise (as R10A2's census and pair tests).
#   flagproc.sh <pir for decoders> <rows jsonl[.gz] (all rows, abort=0)> <n_total> <out dir> <name>
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
pir=$1; src=$2; nt=$3; W=$4; nm=$5
mkdir -p $W/u $W/uf; U=$W/u/s10qcrx.SI1000.0.001.s0; [ -n "$nm" ] && U=$W/u/s10qcrx.SI1000.0.001.s$nm
cd $P
[ -f $U.flag.jsonl ] || python3 $R/code/splitj.py $pir $src $U.base.jsonl $U.flag.jsonl > $U.split.log
[ -f $U.engine.json.src ] || echo '{"agg":{"shots":'$nt',"counts":{"accepted":0,"completed":0,"aborted":0},"abort_hist":{}}}' > $U.base.engine.json
[ -f $U.added.json ] || python3 $R/code/mkunion.py $pir $U.base.jsonl $U.flag.jsonl $nt $U SF1 > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $R/code/t60s.py $pir $U.jsonl $nt $U.added.json $U.t60s.npz > $U.t60s.log 2>&1
[ -f $W/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$U::$W/uf/$(basename $U)" $pir 1.4e-05 s10qcrx SI1000 p=0.001
echo "$(date +%T) flagproc done $W $nm" >> $R/out/flagproc.log
