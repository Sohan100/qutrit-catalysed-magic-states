# Extract the slot codes of the recovered shots of a Steane-catalyst chunk (agent R3P_posterior)
#   python3 prep5.py pir chunk.jsonl[.gz] cand.npz out.npz
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from post.soft import pir_det_tags
from slots import Slots
from shots import load_rows
pir, shots, candf, out = sys.argv[1:5]
tags = pir_det_tags(pir); ndet = max(tags) + 1
outer = json.load(open(pir[:-4] + '.outer.json'))
SL = Slots(pir)
c = np.load(candf)
idx = c['idx_rec']
r = load_rows(shots, ndet, len(outer['data_ids']))
C = SL.codes(r['D'][idx])
np.savez(out, cX=C['X'], cZ=C['Z'], idx_rec=idx, pwX=c['pwX'], pwZ=c['pwZ'], est_cat=c['est_cat'], F=c['F'],
         mu_X=c['mu_X'], mu_Z=c['mu_Z'], n_total=c['n_total'], n_ok=c['n_ok'])
print(out, len(idx))
