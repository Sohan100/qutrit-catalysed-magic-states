#!/bin/bash
# stage1b.py on one chunk, then the forced gap (gap72.py, into <stem>.gapb.npz) of every shot it adds to
# the flagged set.   stage1b.sh <noise> <p> <seed>
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
tag=$P72/out/prod/p72.$1.$2.s$3
pir=$P72/pir/p72_$1_$2.pir
q=$(python -c "import qrule72; print(qrule72.q0('$1', $2))")
[ -f $tag.stage1b.npz ] || python stage1b.py $pir $q $tag.dec.npz
python -c "
import numpy as np; s=np.load('$tag.stage1.npz'); b=np.load('$tag.stage1b.npz')
add=np.flatnonzero(b['disagree'] & ~s['flag']); np.save('$tag.flagrows_b.npy', add); print('added to the flagged set', len(add))"
python gap72.py $pir $q $tag.dec.npz $tag.gapb.npz $tag.flagrows_b.npy
