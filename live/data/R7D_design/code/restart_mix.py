"""Catalyst restart priced exactly: attempts whose catalyst preparation passes on the first try come from the base pool,
attempts that needed a retry from the W2 pool (outer preparation two rounds longer, the catalyst prepared right before
the first layer).  Per outer-code attempt: Y_R(c) = (1-f) n0(c)/N0ok + f n1(c)/N1ok, P_R(c) is the weighted mean
infidelity, f = CPREP abort fraction of the base pool, Nok = attempts whose preparation passed.  Two or more retries
(probability f^2) are approximated by the W2 statistics.
    python restart_mix.py <out.json> --base <glob> [<glob>...] --w2 <glob> [<glob>...]"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'stack7'))
import points as P
sys.path.insert(0, P.CODE['r2i'])
import r2i_table as T
a = sys.argv[1:]
out_f = a[0]
i0, i1 = a.index('--base'), a.index('--w2')
gb, gw = a[i0 + 1:i1], a[i1 + 1:]
def pool(globs):
    stems = P.stems_of(globs)
    noise = P.noise_of(stems[0])
    ch = []
    for st in stems:
        r = T.load_chunk({'tag': st, 'out': st}, noise)
        # finished chunks only (a running chunk may already have its pass files)
        if 'pass_rec' in r and 'grow_prod' in r and 'grow_rec' in r and (noise != 'SD6' or 'pass_D' in r):
            ch.append(r)
    nt = sum(r['n_total'] for r in ch)
    nc = sum(int(r.get('vol', {}).get('n_cprep', 0)) for r in ch)
    return ch, nt, nc, noise
cb, ntb, ncb, noise = pool(gb)
cw, ntw, ncw, _ = pool(gw)
f = ncb / ntb
res = dict(noise=noise, base=dict(n_total=ntb, n_cprep=ncb, chunks=len(cb)), w2=dict(n_total=ntw, n_cprep=ncw, chunks=len(cw)),
           f=f, arms={})
arms = [('pass:C', ('pass', 'C'))]
if all('pass_D' in r for r in cb + cw):
    arms.append(('pass:CD', ('pass', 'CD')))
if all('grow_prod' in r and 'grow_rec' in r for r in cb + cw):
    arms.append(('grow:ZM+C', ('grow', 'CA')))
for name, arm in arms:
    s0, b0, _ = T.arm_arrays(cb, arm)
    s1, b1, _ = T.arm_arrays(cw, arm)
    w0 = (1 - f) / (ntb - ncb); w1 = f / (ntw - ncw)
    s = np.concatenate([s0, s1]); b = np.clip(np.concatenate([b0, b1]), 0, None)
    w = np.concatenate([np.full(len(s0), w0), np.full(len(s1), w1)])
    src = np.concatenate([np.zeros(len(s0), int), np.ones(len(s1), int)])
    fin = np.isfinite(s); s, b, w, src = s[fin], b[fin], w[fin], src[fin]
    o = np.argsort(s, kind='stable'); s, b, w, src = s[o], b[o], w[o], src[o]
    Y = np.cumsum(w); PP = np.cumsum(w * b) / Y
    k0 = np.cumsum((b > 1e-6) & (src == 0)); k1 = np.cumsum((b > 1e-6) & (src == 1))
    # conditional yields of each pool alone (first-try and retry statistics), plain base for reference
    y0 = np.cumsum(src == 0) / (ntb - ncb); y1 = np.cumsum(src == 1) / (ntw - ncw)
    r = dict(Ymax=float(Y[-1]), y_at_p=[])
    for t in (1e-5, 3e-6, 1e-6, 3e-7):
        ok = np.flatnonzero(PP <= t)
        if len(ok):
            j = ok[-1]
            r['y_at_p'].append(dict(target=t, Y=float(Y[j]), P=float(PP[j]), k_base=int(k0[j]), k_w2=int(k1[j]),
                                    y_first=float(y0[j]), y_retry=float(y1[j]), cut=float(s[j])))
    # unpaired test of the waiting cost: base vs W2, each conditional on a passed preparation, at fixed conditional Y
    from scipy.stats import binomtest
    tests = []
    o0 = np.argsort(s0, kind='stable'); o1 = np.argsort(s1, kind='stable')
    bb0 = np.clip(b0[o0], 0, None) > 1e-6; bb1 = np.clip(b1[o1], 0, None) > 1e-6
    for Yc in (0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15):
        n0 = int(np.ceil(Yc * (ntb - ncb))); n1 = int(np.ceil(Yc * (ntw - ncw)))
        if n0 <= len(s0) and n1 <= len(s1) and np.isfinite(s0[o0][n0 - 1]) and np.isfinite(s1[o1][n1 - 1]):
            k0_, k1_ = int(bb0[:n0].sum()), int(bb1[:n1].sum())
            pv = binomtest(k1_, k0_ + k1_, n1 / (n0 + n1)).pvalue if k0_ + k1_ else 1.0
            tests.append(dict(Yc=Yc, k_base=k0_, n_base=n0, k_w2=k1_, n_w2=n1, p=pv))
    r['ymax_cond_base'] = float(np.isfinite(s0).sum() / (ntb - ncb)); r['ymax_cond_w2'] = float(np.isfinite(s1).sum() / (ntw - ncw))
    r['tests'] = tests
    res['arms'][name] = r
    print('   cond Ymax base %.4f W2 %.4f | ' % (r['ymax_cond_base'], r['ymax_cond_w2']) + ' | '.join(
        'Yc%.2f %d/%d vs %d/%d p=%.2g' % (t['Yc'], t['k_base'], t['n_base'], t['k_w2'], t['n_w2'], t['p']) for t in tests))
    print('%-10s f %.4f Ymax %.4f ' % (name, f, r['Ymax']) + ' '.join(
        'Y@%g=%.4f(k %d+%d, first %.4f, retry %.4f)' % (e['target'], e['Y'], e['k_base'], e['k_w2'], e['y_first'], e['y_retry'])
        for e in r['y_at_p']))
json.dump(res, open(out_f, 'w'), indent=1)
