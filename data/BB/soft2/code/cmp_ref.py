"""Distance of each decoder from the exact minimum-weight reference (ILP) on a shot subset.
    python cmp_ref.py <tag> <suffix e.g. .sub300_20 or ''> [ref=ilp]
Per decoder and sector: share of shots whose lighter-class weight equals the exact minimum (within 1e-6 nats), share
whose heavier-class weight equals the exact constrained minimum, share with the same predicted class, the mean and
largest overestimate of the gap (dB), and logical failures (1 - F > 1e-6) on the subset.  The production decoder
(bb6) joins with its slice-decoder class weights when its npz exists.
"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa

tag, sfx = sys.argv[1], sys.argv[2]
ref = sys.argv[3] if len(sys.argv) > 3 else 'ilp'
R = np.load('%s/%s.dec_%s%s.npz' % (OUT, tag, ref, sfx))
sub = R['sub']
entries = []
for f in sorted(glob.glob('%s/%s.dec_*%s.npz' % (OUT, tag, sfx))):
    name = re.search(r'\.dec_(.+?)%s\.npz$' % re.escape(sfx), f).group(1)
    z = np.load(f)
    if not np.array_equal(z['sub'], sub):
        continue
    entries.append((name, z['wX'], z['wZ'], z['predX'], z['predZ'], z['F'], z['gX'], z['gZ']))
pf = '%s/%s.jsonl.bb6.npz' % (OUT, tag)
if os.path.exists(pf):
    z = np.load(pf)
    F = z['F'][sub]
    pX = (z['zX'][sub][:, 1] > z['zX'][sub][:, 0]).astype(np.uint8)
    pZ = (z['zZ'][sub][:, 1] > z['zZ'][sub][:, 0]).astype(np.uint8)
    entries.append(('prod_slice', z['wX'][sub], z['wZ'][sub], pX, pZ, F, z['gX'][sub], z['gZ'][sub]))
print('%s subset %d shots, reference %s' % (tag, len(sub), ref))
print('%-12s | %s | %s | fails' % ('decoder', 'X: lo=ref hi=ref same-pred dgap-mean dgap-max',
                                   'Z: lo=ref hi=ref same-pred dgap-mean dgap-max'))
for name, wX, wZ, pX, pZ, F, gX, gZ in entries:
    cells = []
    for s, W, pr, g in (('X', wX, pX, gX), ('Z', wZ, pZ, gZ)):
        Wr = R['w' + s]
        lo_r = Wr.min(axis=1)
        hi_r = Wr.max(axis=1)
        lo = W.min(axis=1)
        hi = W.max(axis=1)
        okr = np.isfinite(lo_r) & np.isfinite(hi_r)
        e_lo = np.abs(lo - lo_r)[okr] < 1e-6
        e_hi = np.abs(hi - hi_r)[okr] < 1e-6
        same = (pr == R['pred' + s])[okr]
        gr = R['g' + s][okr]
        gg = np.asarray(g, dtype=float)[okr]
        dg = np.where(np.isfinite(gg), gg - gr, np.nan)
        cells.append('%.3f %.3f %.3f %+.2f %+.1f' % (e_lo.mean(), e_hi.mean(), same.mean(), np.nanmean(dg),
                                                     np.nanmax(np.abs(dg))))
    print('%-12s | %s | %s | %d' % (name, cells[0], cells[1], (1 - F > 1e-6).sum()))
