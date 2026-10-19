# Copy by agent R9D_deep of R7H's catfilter_r7h.py (path set by r8paths).
# Stream filter for catalyst-only strat runs of the set-2 passes: read engine JSON lines from a file or FIFO, keep the
# rows that the SoftBB acceptance rule accepts (catalyst rule, lambda = 1, no post-selected detector), write them out,
# and write counts.  The rule is the one SoftBB applies: the qudit-level rule for Steane catalysts (post/softcat_q.py),
# TL2 with a zero final syndrome otherwise.
#   catfilter.py pir in.jsonl out.jsonl counts.json
import sys, json, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r8paths  # noqa: F401  (agent R9D_deep: protosim root on the cloud, the sandbox and the Windows worker)
from post.softcat import CatalystSeries
from post.softcat_q import QuditRule
from post.decoders import CatalystFinal
from post.soft import pir_det_tags
pir, src, dst, cnt = sys.argv[1:5]
tags = pir_det_tags(pir); ndet = max(tags) + 1
ps = np.array([('PS' in tags[j]) for j in range(ndet)])
steane = any(l.startswith('QLINK_CATBLOCK') for l in open(pir))
if steane:
    R = QuditRule(pir)
else:
    cs = CatalystSeries(pir)
    cf = CatalystFinal(json.load(open(pir[:-4] + '.meta.json'))['meta']['catalyst'])
n_rows = n_keep = n_lam0 = n_int = 0
OUTER = set(j for j, t in tags.items() if 'OUT' in t)
fo = open(dst, 'w')
lam0 = open(dst[:-6] + '.lam0.jsonl', 'w')
buf = []
def flush(buf):
    global n_keep, n_lam0
    keep = [d for d in buf if d.get('st') in ('accepted', 'completed') and 'fin' in d]
    if not keep:
        return
    D = np.zeros((len(keep), ndet), dtype=np.uint8)
    for i, d in enumerate(keep):
        for j in d.get('det', []):
            D[i, j] = 1
    nops = ~D[:, ps].any(axis=1)
    if steane:
        catok, M = R.accept(D, [d['fin'] for d in keep])
        lam = R.lam(M)
    else:
        lam, s0 = cf.decode([d['fin'] for d in keep], correct=False)
        lam = np.asarray(lam)
        catok = np.asarray(s0) & cs.accept_matrix2(D)
    ok = catok & nops & (lam == 1)
    masked = catok & nops & (lam != 1)
    # keep only the rows that can fail: an outer detector fired (the decoder acts) or the raw output is not ideal
    # (an empty-syndrome failure); every other accepted row has F = 1 after decoding
    outer_fired = np.array([any(j in OUTER for j in d.get('det', [])) for d in keep])
    rawbad = np.array([d.get('F', 1.0) < 1 - 1e-9 for d in keep])
    global n_int
    for i in np.flatnonzero(ok & (outer_fired | rawbad)):
        fo.write(json.dumps(keep[i]) + '\n')
        n_int += 1
    for i in np.flatnonzero(masked):
        lam0.write(json.dumps(keep[i]) + '\n')
    n_keep += int(ok.sum()); n_lam0 += int(masked.sum())
for line in open(src):
    n_rows += 1
    try:
        _d = json.loads(line)
    except ValueError:
        _d = json.loads(line.rstrip('\n') + '}')      # agent R7H: the engine's single-mode dump lacks the outer brace
    if "shot" in _d:
        _s = _d.pop("shot"); _s.update({k: _d[k] for k in ("loc", "k", "sample", "op", "tick") if k in _d}); _d = _s
    buf.append(_d)
    if len(buf) >= 4000:
        flush(buf); buf = []
flush(buf)
fo.close(); lam0.close()
json.dump(dict(rows=n_rows, kept=n_keep, lam_not1=n_lam0, interesting=n_int, rule='qudit' if steane else 'tl2'), open(cnt, 'w'))
print('rows %d kept %d (written %d with an outer detector or raw F < 1; lambda != 1 otherwise accepted %d)' % (n_rows, n_keep, n_int, n_lam0))
