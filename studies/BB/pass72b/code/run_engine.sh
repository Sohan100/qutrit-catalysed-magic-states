#!/bin/bash
# One engine chunk of the pass: direct mode, abort=1 (the outer detectors are not post-selected, so a shot aborts
# only at a catalyst-preparation or copy-flag detector), rows gzipped.
#   run_engine.sh <noise> <p> <shots> <seed> [outdir]
# Writes <outdir>/p72.<noise>.<p>.s<seed>.jsonl.gz and .engine.json (agg.shots = attempts of the chunk).
P72=@QCAT_ROOT@/studies/BB/pass72b
E=@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12
noise=$1; p=$2; shots=$3; seed=$4; od=${5:-$P72/out}
mkdir -p $od
tag=$od/p72b.$noise.$p.s$seed
[ -s $tag.engine.json ] && exit 0
grep -q "^$seed " $P72/seeds.txt || echo "$seed $noise $p $shots $(date +%F) $(basename $od)" >> $P72/seeds.txt
$E $P72/pir/p72b_${noise}_${p}.pir direct shots=$shots seed=$seed abort=1 out=$tag.jsonl > $tag.engine.json.tmp && \
  gzip -f $tag.jsonl && mv $tag.engine.json.tmp $tag.engine.json
