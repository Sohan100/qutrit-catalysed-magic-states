#!/bin/bash
# R12R: growth-level check (11x11, no growth noise) of the RC rows of a check record (census or pair test).
#   rcgrowchk.sh <pir> <tag> <growth out stem>
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10
pir=$1; T=$2; G=$3; mkdir -p $(dirname $G)
cd @QCAT_ROOT@/root/home/claude/work/protosim
python3 - $pir $T <<'PY'
import sys, json, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/data/R12R_rtcorr/code')
import rcpatch
from rcpatch import model
from post.soft import SoftAnalyzer
pir, T = sys.argv[1], sys.argv[2]
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=1.4e-5, rej_mode='mark')
sh = A.load(T + '.jsonl'); idx = np.flatnonzero(sh['ok'])
act = model(pir).activity(sh['D'][idx])
json.dump(dict(added=[dict(pos=int(p)) for p in idx[act]]), open(T + '.rcsub.json', 'w'))
print('RC rows', int(act.sum()), 'of', len(idx))
PY
R11Y_SUBSET=$T.rcsub.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 env STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x python3 $R/code/rc_run.py $S/stage.py growth "$T::$G" $pir 1.4e-05 s10qcrx SI1000 p=0.001
python3 - $G <<'PY'
import sys, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code/stack10')
from r2i_table import zm
g = np.load(sys.argv[1] + '.r2iG.npz')
gZm, FZm = zm(g['p_F'], g['p_WpZ'], g['p_WtZ'], g['p_FZt'])
sc = np.minimum(g['p_gX'], gZm); bad = 1 - FZm > 1e-6
print('growth rows %d failures %d top scores %s' % (len(FZm), bad.sum(), sorted(np.round(sc[bad], 1))[-5:]))
PY
