"""R11Y: candidate hist (hist10 format) = base hist of the chunks + their added flagged rows under a soft-flag rule.
    python3 mkhistF.py <out.json> <base hist.json> <rule SF0|SF1> <added dir (holds u/ and uf/)> [growth QR per entering shot]
Pass arm key est = 0.75 pwX + pwZ (log10 bins); growth arm key = -min(gX, gZM) dB.  Volume: growth arm + QR per added row
(the flags of s10q are read in the last pass tick, so the pass volume of a flagged attempt does not change)."""
import sys, json, os
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code'); sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10')
import sb
from r2i_table import zm
out, basef, rule, adir = sys.argv[1:5]
CAPDB = float(os.environ.get("SF_CAP_DB", "0") or 0)   # R12R: cap of the added rows growth score (dB), 0 = none
QR = float(sys.argv[5]) if len(sys.argv) > 5 else sb.GROWTH_QR11
H = json.load(open(basef))
bins = {a: sb.bins_of(H, a) for a in H['arms']}
nadd = 0; fails = []
for c in H['chunks']:
    U = os.path.join(adir, 'u', c); G = os.path.join(adir, 'uf', c + '.r2iG.npz')
    if not (os.path.exists(U + '.t60s.npz') and os.path.exists(G)):
        raise SystemExit('missing added rows for ' + c)
    a = json.load(open(U + '.added.json'))['added']
    sil = {x['pos']: (x['silent'] if rule == 'SF0' else x.get('pfsilent', x['silent'])) for x in a}
    t = np.load(U + '.t60s.npz')
    if len(t['pos']) == 0:   # no flagged row added (seen at p = 1e-7): the growth record has no p_* arrays
        continue
    g = np.load(G)
    assert np.array_equal(t['pos'], g['p_idx'])
    m = np.array([sil[int(p)] for p in t['pos']], bool) if rule in ('SF0', 'SFp') else np.ones(len(t['pos']), bool)
    gZm, FZm = zm(g['p_F'], g['p_WpZ'], g['p_WtZ'], g['p_FZt'])
    k1 = np.minimum(g["p_gX"], gZm)
    if CAPDB > 0:
        k1 = np.minimum(k1, CAPDB)
    est = 0.75 * t['pwX'] + t['pwZ']
    if CAPDB > 0:
        est = np.maximum(est, 10 ** (-CAPDB / 10))
    sb.add_shots(bins['pass:C'], est[m], (1 - t['F'])[m], True)
    sb.add_shots(bins['grow:ZM+C'], -k1[m], (1 - FZm)[m], False)
    nadd += int(m.sum())
    for i in np.flatnonzero(m & (1 - FZm > 1e-6)):
        fails.append(dict(chunk=c, pos=int(t['pos'][i]), score=float(k1[i]), inf=float(1 - FZm[i]), pass_db=float(-10 * np.log10(max(est[i], 1e-300)))))
for a in H['arms']:
    H['arms'][a]['bins'] = [[int(b), int(v[0]), int(v[1]), float(v[2])] for b, v in sorted(bins[a].items())]
    H['arms'][a]['n_acc'] = int(sum(v[0] for v in bins[a].values()))
    if a.startswith('grow'):
        H['arms'][a]['V'] += QR * nadd; H['arms'][a]['VR'] += QR * nadd
H['r11y'] = dict(rule=rule, added=nadd, added_fail=sorted(fails, key=lambda x: -x['score'])[:20])
json.dump(H, open(out, 'w'))
print('added', nadd, 'failures among added', len(fails), 'top', [round(f['score'], 1) for f in sorted(fails, key=lambda x: -x['score'])[:5]])
