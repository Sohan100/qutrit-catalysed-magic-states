#!/bin/bash
# Calibration, second part (glaser): full Tesseract gaps (all four classes) of every calibration row GARI gets wrong
# that the first part did not reach, then the SI1000 1e-3 calibration rows (failures plus the first 100 of the
# random sample), resuming into the same .calgap.npz files.
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
for x in "SD6 0.0005 210002" "SD6 0.001 210003" "SI1000 0.0005 210004" "SI1000 0.001 210005"; do set -- $x
  D=$P72/out/cal/p72.$1.$2.s$3
  q=$(python -c "import qrule72; print(qrule72.q0('$1', $2))")
  python -c "
import numpy as np, os; z=np.load('$D.dec.npz'); S=len(z['F'])
bad=np.flatnonzero(1-z['F']>1e-6)
if os.path.exists('$D.calrows.npy'): rows=np.load('$D.calrows.npy')
else:
    rng=np.random.default_rng(5); r=rng.choice(S, min(300,S), replace=False); rows=np.unique(np.concatenate([bad, r])); np.save('$D.calrows.npy', rows)
first=rows[:100]
sel=np.unique(np.concatenate([bad, first])); np.save('$D.calrows2.npy', sel); print('$1 $2 rows', len(sel), 'bad', len(bad))"
  FULL=1 python gap72.py $P72/pir/p72_$1_$2.pir $q $D.dec.npz $D.calgap.npz $D.calrows2.npy
done
