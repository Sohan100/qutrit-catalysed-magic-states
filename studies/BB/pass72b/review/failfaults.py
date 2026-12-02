"""Reviewer: what the production failures at 1e-3 are made of.

For every GARI failure (verify72b.py's list) and a random sample of good accepted shots, the engine's own fault
list (repro.py, same seed with logf=1) is mapped fault by fault to sigcheck.py's single-fault signatures. Per shot:
  nf             faults the engine drew;
  nsig           faults with a nonzero mirror signature (the decoder sees them);
  nrej           faults that alone would be rejected (no signature recorded, e.g. catalyst faults);
  lin            the XOR of the single-fault signatures equals the shot's mirror syndrome (when nrej == 0);
  cls_lin        the XOR of the single-fault true classes equals the shot's true class;
  W_act          DEM weight of the actual faults, sum of ln((1 - p)/p) of their DEM mechanisms (nats);
  W_true, W_gari Tesseract forced weights of the true class and of GARI's class (failgap.npz, beam 8, two orders);
  parts          faults by circuit part, and the Z-type outer-data faults in each gate.
If W_act < W_true the forced decoder missed a lighter solution in the true class and the gap is overstated.

    python failfaults.py <noise> <out json>
"""
import collections
import glob
import gzip
import json
import os
import sys

import numpy as np

P72 = '@QCAT_ROOT@/studies/BB/pass72b'
DB = 10.0 / np.log(10.0)
noise, jout = sys.argv[1], sys.argv[2]
p = '0.001'
ver = json.load(open('out/verify72b.json'))['%s %s' % (noise, p)]
fs = sorted(glob.glob('tmp/sig/%s.*.npz' % noise), key=lambda f: int(f.split('.')[-2]))
parts = [np.load(f, allow_pickle=True) for f in fs]
loc = np.concatenate([d['loc'] for d in parts])
pau = np.concatenate([d['pauli'] for d in parts])
st = np.concatenate([d['status'] for d in parts])
prt = np.concatenate([d['part'] for d in parts])
ct = np.concatenate([d['ctrue'] for d in parts])
demp = np.concatenate([d['demp'] for d in parts])
nd = int(parts[0]['nd'])
syn = np.concatenate([np.unpackbits(d['syn'], axis=1)[:, :nd] for d in parts])
key = {(int(l), tuple(int(x) for x in pp)): i for i, (l, pp) in enumerate(zip(loc, pau))}
# which Z-type detectors (X checks) a signature touches: type from the mirror
sys.path.insert(0, P72 + '/code')
import mkpir  # noqa: E402,F401
from mirror72 import JointMirror  # noqa: E402
import qrule72  # noqa: E402
M = JointMirror('%s/pir/p72b_%s_%s.pir' % (P72, noise, p), qrule72.q0(noise, float(p)))
typ = M.typ


def analyse(faults, s_obs, c_true):
    nf = len(faults)
    idx = []
    nrej = 0
    nmiss = 0
    for f in faults:
        k = key.get((int(f[0]), tuple(int(x) for x in f[1:5])))
        if k is None:
            nmiss += 1
            continue
        if st[k] < 0:
            nrej += 1
            continue
        idx.append(k)
    idx = np.array(idx, dtype=int)
    sig = [k for k in idx if st[k] == 2]
    x = np.zeros(nd, dtype=np.uint8)
    c = 0
    W = 0.0
    for k in idx:
        x ^= syn[k]
        c ^= int(ct[k])
    for k in sig:
        W += np.log((1 - demp[k]) / demp[k])
    pc = collections.Counter(str(prt[k]) for k in idx)
    # Z-type (X-check-seen) signatures on outer data during the gates
    zdat = sum(1 for k in sig if str(prt[k]) == 'outer data, gates' and syn[k][typ == 1].any())
    return dict(nf=nf, nsig=len(sig), nrej=nrej, nmiss=nmiss,
                lin=bool(nrej == 0 and nmiss == 0 and np.array_equal(x, s_obs)),
                cls_lin=bool(nrej == 0 and nmiss == 0 and c == c_true), W_act=float(W),
                parts=dict(pc), zdat_gates=zdat)


res = []
rng = np.random.default_rng(230003)
stems = {int(f.split('.s')[-1][:6]): f[:-8] for f in glob.glob('%s/out/prod/p72b.%s.%s.s*.dec.npz' % (P72, noise, p))}
good_rows = []
for ch, stem in sorted(stems.items()):
    z = np.load(stem + '.dec.npz')
    fl = json.load(gzip.open('tmp/repro/%s.%s.s%d.json.gz' % (noise, p, ch), 'rt'))['faults']
    synall = np.unpackbits(z['syn'], axis=1)[:, :int(z['nd'])]
    fg = np.load(stem + '.failgap.npz')
    Wc = {int(r): w for r, w in zip(fg['rows'], fg['Wc'])}
    for f in [f for f in ver['fail_list'] if f['chunk'] == ch]:
        r = f['row']
        a = analyse(fl[str(int(z['s'][r]))], synall[r], f['ctrue'])
        w = Wc.get(r)
        a.update(f)
        a['W_gari'] = float(w[f['chat']]) if w is not None else None
        a['W_true'] = float(w[f['ctrue']]) if (w is not None and np.isfinite(w[f['ctrue']])) else None
        res.append(a)
    # a random sample of good shots for comparison
    good = np.flatnonzero(1 - z['F'] <= 1e-6)
    for r in rng.choice(good, 250, replace=False):
        a = analyse(fl[str(int(z['s'][r]))], synall[r], int(z['pred'][r, 0]) + 2 * int(z['pred'][r, 1]))
        a.update(chunk=ch, row=int(r), good=True)
        good_rows.append(a)
fail = [a for a in res]
conf = [a for a in res if a['full'] >= 30]
summary = dict(noise=noise, failures=len(fail),
               lin_rate_fail=float(np.mean([a['lin'] for a in fail if a['nrej'] == 0 and a['nmiss'] == 0])),
               cls_lin_rate_fail=float(np.mean([a['cls_lin'] for a in fail if a['nrej'] == 0 and a['nmiss'] == 0])),
               nrej_any_fail=int(sum(a['nrej'] > 0 for a in fail)), nmiss_any=int(sum(a['nmiss'] > 0 for a in fail)),
               lin_rate_good=float(np.mean([a['lin'] for a in good_rows if a['nrej'] == 0 and a['nmiss'] == 0])),
               nf_fail_mean=float(np.mean([a['nf'] for a in fail])), nf_good_mean=float(np.mean([a['nf'] for a in good_rows])),
               nsig_fail_mean=float(np.mean([a['nsig'] for a in fail])),
               nsig_good_mean=float(np.mean([a['nsig'] for a in good_rows])),
               zdat_fail_mean=float(np.mean([a['zdat_gates'] for a in fail])),
               zdat_good_mean=float(np.mean([a['zdat_gates'] for a in good_rows])),
               W_act_minus_W_true_dB=sorted([round((a['W_act'] - a['W_true']) * DB, 1) for a in fail
                                             if a['W_true'] is not None and a['lin']]),
               n_W_true_known=int(sum(a['W_true'] is not None for a in fail)))
conf_out = [dict(chunk=a['chunk'], row=a['row'], full=a['full'], F=a['F'], nf=a['nf'], nsig=a['nsig'], nrej=a['nrej'],
                 lin=a['lin'], cls_lin=a['cls_lin'], W_act_dB=round(a['W_act'] * DB, 1),
                 W_true_dB=None if a['W_true'] is None else round(a['W_true'] * DB, 1),
                 W_gari_dB=None if a['W_gari'] is None else round(a['W_gari'] * DB, 1), zdat=a['zdat_gates'],
                 parts=a['parts'], tcl=a['tcl'], ctrue=a['ctrue'], chat=a['chat'], nev=a['nev']) for a in conf]
summary['confident'] = conf_out
json.dump(dict(summary=summary, fail=fail, good=good_rows), open(jout, 'w'), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str))
