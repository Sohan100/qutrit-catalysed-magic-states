#!/bin/bash
# Diagnostic, not part of the score: the full Tesseract gap of every production shot that GARI gets wrong (gap72.py,
# three classes), so that we can count the failures each first-stage rule leaves unflagged and whether their gap is
# below G_op = 30 dB (a first-stage miss).   failgap72.sh <noise> <p> <seed>
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72b
cd $P72/code
tag=$P72/out/prod/p72b.$1.$2.s$3
q=$(python -c "import qrule72; print(qrule72.q0('$1', $2))")
python -c "
import numpy as np; z=np.load('$tag.dec.npz')
r=np.flatnonzero(1-z['F']>1e-6); np.save('$tag.failrows.npy', r); print('failures', len(r))"
python gap72.py $P72/pir/p72b_$1_$2.pir $q $tag.dec.npz $tag.failgap.npz $tag.failrows.npy
