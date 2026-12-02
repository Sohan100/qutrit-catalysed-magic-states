#!/bin/bash
# Tesseract forced gaps (all four classes) on the calibration rows of one point:
# every row GARI gets wrong plus a uniform random sample of 300 rows (numpy seed 5) of the calibration chunk.
#   run_calgap.sh <noise> <p> <seed>
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
noise=$1; p=$2; seed=$3
D=$P72/out/cal/p72.$noise.$p.s$seed
q=$(python -c "import qrule72; print(qrule72.q0('$noise', $p))")
python -c "
import numpy as np; z=np.load('$D.dec.npz'); S=len(z['F'])
bad=np.flatnonzero(1-z['F']>1e-6); rng=np.random.default_rng(5); r=rng.choice(S, min(300,S), replace=False)
rows=np.unique(np.concatenate([bad, r])); np.save('$D.calrows.npy', rows); print('calibration rows', len(rows), 'bad', len(bad))"
FULL=1 python gap72.py $P72/pir/p72_${noise}_$p.pir $q $D.dec.npz $D.calgap.npz $D.calrows.npy
