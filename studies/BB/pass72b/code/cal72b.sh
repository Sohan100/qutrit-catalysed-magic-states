#!/bin/bash
# Calibration chunk of one point (as pass72's out/cal): engine chunk (run_engine.sh into out/cal), joint GARI-NMS-8
# (dec72.py), then the full Tesseract forced gap with all four classes (FULL=1 gap72.py) of every row GARI gets wrong
# plus 100 uniform random rows (numpy seed = chunk seed) -> out/cal/p72b.<noise>.<p>.s<seed>.calgap.npz.
#   cal72b.sh <noise> <p> <shots> <seed>
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
noise=$1; p=$2; shots=$3; seed=$4
od=../out/cal; mkdir -p $od
od=$(cd $od && pwd)
./run_engine.sh $noise $p $shots $seed $od || exit 1
tag=$od/p72b.$noise.$p.s$seed
pir=../pir/p72b_${noise}_$p.pir
q=$(python -c "import qrule72; print(qrule72.q0('$noise', $p))")
[ -f $tag.dec.npz ] || nice -n 10 python dec72.py $pir $tag.jsonl.gz $q $tag.dec.npz
python -c "
import numpy as np; z=np.load('$tag.dec.npz'); F=z['F']
bad=np.flatnonzero(1-F>1e-6); rng=np.random.default_rng($seed)
good=np.flatnonzero(1-F<=1e-6); rnd=rng.choice(good, min(100, len(good)), replace=False)
rows=np.unique(np.concatenate([bad, rnd])); np.save('$tag.calrows.npy', rows); print('calibration rows', len(rows), 'failures', len(bad))"
FULL=1 nice -n 10 python gap72.py $pir $q $tag.dec.npz $tag.calgap.npz $tag.calrows.npy
