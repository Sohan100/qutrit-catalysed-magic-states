#!/bin/bash
# R11Y: SF0 rows of every finished chunk in a run dir that lacks them.  hoFall.sh <run dir> <pir> <q> <noise> <p> <out dir> <flip>
R=@QCAT_ROOT@/studies/R11Y_yield; W=$1; pir=$2; q=$3; noise=$4; p=$5; O=$6; flip=$7
for g in $(ls ${W}f/*.r2iG.npz 2>/dev/null); do
  stem=$(basename $g .r2iG.npz)
  [ -f $O/uf/$stem.r2iG.npz ] && continue
  [ -f $W/$stem.flag.jsonl.gz ] || [ -f $W/$stem.flag.jsonl ] || continue
  bash $R/code/hoF.sh $W $stem $pir $q $noise $p SFp $O $flip >> $R/out/hoF_run.log 2>&1
done
