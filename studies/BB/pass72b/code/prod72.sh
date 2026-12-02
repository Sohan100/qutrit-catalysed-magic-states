#!/bin/bash
# One production chunk: engine (run_engine.sh) then joint GARI-NMS-8 decoding (dec72.py) with q0 of qrule72.py.
#   prod72.sh <noise> <p> <shots> <seed>
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72b
cd $P72/code
noise=$1; p=$2; shots=$3; seed=$4
od=$P72/out/prod
./run_engine.sh $noise $p $shots $seed $od || exit 1
tag=$od/p72b.$noise.$p.s$seed
q=$(python -c "import qrule72; print(qrule72.q0('$noise', $p))")
[ -f $tag.dec.npz ] || python dec72.py $P72/pir/p72b_${noise}_$p.pir $tag.jsonl.gz $q $tag.dec.npz
