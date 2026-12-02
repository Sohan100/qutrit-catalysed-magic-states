#!/bin/bash
# R11Y check run (census or pairs) of a candidate on top of a base check chunk: changed + kept rows only, growth without
# growth noise.  candchk.sh <base tag> <cand rows jsonl> <decoder pir> <q> <noise> <p> <rules> <out dir> [flip]
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
B=$1; CJ=$2; DP=$3; q=$4; noise=$5; p=$6; rules=$7; O=$8; flip=${9:-x}
stem=$(basename $B); mkdir -p $O/u $O/uf; U=$O/u/$stem
cd $P
nt=$(python3 -c "import json; print(json.load(open('$B.engine.json'))['agg']['shots'])")
[ -f $U.added.json ] || python3 $R/code/cand11.py prep $B $CJ $DP $U $rules > $U.prep.log 2>&1
[ -f $U.t60s.npz ] || python3 $R/code/t60s.py $DP $U.jsonl $nt $U.added.json $U.t60s.npz $q > $U.t60s.log 2>&1
[ -f $U.r2iC.npz ] || R11Y_SUBSET=$U.added.json python3 $R/code/candidate11.py $DP $U.jsonl $nt $q $U.r2iC.npz 2e-2 1e-2 > $U.r2iC.log 2>&1
FL="STACK_FLIP1=$flip"; [ "$flip" = none ] && FL="STACK_FLIP1="
[ -f $O/uf/$stem.r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 $FL $S/stage.py growth "$U::$O/uf/$stem" $DP $q ${stem%%.*} $noise p=$p
python3 $R/code/chkcount.py $U $O/uf/$stem > $O/check_$stem.json; cat $O/check_$stem.json
echo "$(date +%T) candchk done $O" >> $R/out/cand11.log
