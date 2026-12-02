#!/bin/bash
# R11Y: C recovery with MAX_RESID=1 on a processed chunk; growth of the extra recovered rows only.
#   ctest.sh <base tag> <out dir> <pir> <q> <noise> <p> <flip>
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
B=$1; O=$2; pir=$3; q=$4; noise=$5; p=$6; flip=$7
stem=$(basename $B); mkdir -p $O/u $O/uf; U=$O/u/$stem
cd $P
nt=$(python3 -c "import json; print(json.load(open('$B.engine.json'))['agg']['shots'])")
bj=$B.jsonl; [ -f $bj ] || bj=$bj.gz
[ -f $U.r2iC.npz ] || MAX_RESID=1 python3 $R/code/candidate11.py $pir $bj $nt $q $U.r2iC.npz 2e-2 1e-2 > $U.r2iC.log 2>&1
python3 - $B $U <<'PY'
import sys, json, numpy as np
B, U = sys.argv[1], sys.argv[2]
old = np.load(B + '.r2iC.npz')['idx_rec']; new = np.load(U + '.r2iC.npz')['idx_rec']
extra = np.setdiff1d(new, old); lost = np.setdiff1d(old, new)
json.dump(dict(added=[dict(pos=int(x), kind='rec2') for x in extra]), open(U + '.added.json', 'w'))
print('old', len(old), 'new', len(new), 'extra', len(extra), 'lost', len(lost))
PY
FL="STACK_FLIP1=$flip"; [ "$flip" = none ] && FL="STACK_FLIP1="
ln -sf $(readlink -f $bj) $U.jsonl${bj##*.jsonl}; cp $B.engine.json $U.engine.json; ls $B.jsonl.q*.npz >/dev/null 2>&1
[ -f $O/uf/$stem.r2iG.npz ] || MAX_RESID=1 R11Y_SUBSET=$U.added.json timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 $FL $S/stage.py growth "$U::$O/uf/$stem" $pir $q ${stem%%.*} $noise p=$p
echo "$(date +%T) ctest done $O $stem" >> $R/out/cand11.log
