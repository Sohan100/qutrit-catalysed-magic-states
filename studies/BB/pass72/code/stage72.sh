#!/bin/bash
# Soft score of one production chunk: the cheap first stage on every catalyst-accepted shot (stage1.py, beam 2,
# threshold 40 dB; switched off at SI1000 1e-3, where every shot is flagged), the Tesseract forced gap (gap72.py, three classes) on every flagged shot, and the same gap on a
# validation sample of 30 unflagged shots (numpy seed = chunk seed) to count first-stage misses.
#   stage72.sh <noise> <p> <seed>
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
noise=$1; p=$2; seed=$3
tag=$P72/out/prod/p72.$noise.$p.s$seed
pir=$P72/pir/p72_${noise}_$p.pir
q=$(python -c "import qrule72; print(qrule72.q0('$noise', $p))")
thr=40; [ "$noise $p" = "SI1000 0.001" ] && thr=inf
[ -f $tag.stage1.npz ] || python stage1.py $pir $q $tag.dec.npz $thr 2
python -c "
import numpy as np; s=np.load('$tag.stage1.npz'); f=s['flag']
np.save('$tag.flagrows.npy', np.flatnonzero(f))
rng=np.random.default_rng($seed); u=np.flatnonzero(~f); np.save('$tag.valrows.npy', np.sort(rng.choice(u, min(30, len(u)), replace=False)))
print('flagged', int(f.sum()), 'of', len(f))"
python gap72.py $pir $q $tag.dec.npz $tag.gap.npz $tag.flagrows.npy
python gap72.py $pir $q $tag.dec.npz $tag.valgap.npz $tag.valrows.npy
