#!/bin/bash
# R11Y candidate chunk on top of a processed base chunk (see cand11.py):
#   cand11.sh <base tag> <base growth stem> <cand engine pir> <decoder pir> <seed> <q> <noise> <p> <rules> <out dir> [flip x|none]
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
B=$1; BG=$2; EP=$3; DP=$4; seed=$5; q=$6; noise=$7; p=$8; rules=$9; O=${10}; flip=${11:-x}
stem=$(basename $B); mkdir -p $O/u $O/uf; U=$O/u/$stem
cd $P
nt=$(python3 -c "import json; print(json.load(open('$B.engine.json'))['agg']['shots'])")
if [ ! -f $U.added.json ]; then
  [ -f $O/$stem.all.jsonl ] || engine/protosim $EP direct shots=$nt seed=$seed abort=0 out=$O/$stem.all.jsonl > $O/$stem.all.engine.json
  python3 $R/code/cand11.py prep $B $O/$stem.all.jsonl $DP $U $rules > $U.prep.log 2>&1 && rm -f $O/$stem.all.jsonl
fi
[ -f $U.t60s.npz ] || python3 $R/code/t60s.py $DP $U.jsonl $nt $U.added.json $U.t60s.npz $q > $U.t60s.log 2>&1
[ -f $U.r2iC.npz ] || R11Y_SUBSET=$U.added.json python3 $R/code/candidate11.py $DP $U.jsonl $nt $q $U.r2iC.npz 2e-2 1e-2 > $U.r2iC.log 2>&1
FL="STACK_FLIP1=$flip"; [ "$flip" = none ] && FL="STACK_FLIP1="
[ -f $O/uf/$stem.r2iG.npz ] || R11Y_SUBSET=$U.added.json timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 $FL $S/stage.py growth "$U::$O/uf/$stem" $DP $q ${stem%%.*} $noise p=$p
python3 $R/code/cand11.py hist $B $BG $U $O/uf/$stem $O/hist_$stem.json > $U.hist.log 2>&1
R11Y_SF0=1 python3 $R/code/cand11.py hist $B $BG $U $O/uf/$stem $O/hist0_$stem.json >> $U.hist.log 2>&1
[ -f $U.jsonl.gz ] || gzip $U.jsonl
echo "$(date +%T) cand11 done $O $stem" >> $R/out/cand11.log
