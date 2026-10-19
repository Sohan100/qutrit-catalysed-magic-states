"""Restart priced for the info-only-prep designs (R7D).  First tries: P-circuit chunks under the strict policy (an
attempt restarts when any CPI detector fired, so the kept first tries are production-prep attempts whose preparation
passed).  Retries: W2-type chunks (outer code two rounds longer, production preparation), conditional on their
preparation passing.  Per outer-code attempt Y_R(c) = (1-f) n0(c)/N0ok + f n1(c)/N1ok with f the strict restart
fraction of the P chunks.  Also prints unpaired tests first try vs retry at fixed conditional yield.
    python pl_mix.py <out.json> <P meta.json> --first <P stem globs> --retry <W2 stem globs>"""
import sys, os, json, gzip, time
T0 = time.time()
BUDGET = float(os.environ.get('PLMIX_BUDGET', '120'))
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'stack7'))
import points as P
sys.path.insert(0, P.CODE['r2i'])
import r2i_table as T
from scipy.stats import binomtest
a = sys.argv[1:]
out_f, meta_f = a[0], a[1]
i0, i1 = a.index('--first'), a.index('--retry')
g0, g1 = a[i0 + 1:i1], a[i1 + 1:]
meta = json.load(open(meta_f))
cpi = set(i for i, g in enumerate(meta['det_tags']) if 'CPI' in g)


def done_stem(st):
    """only chunks whose job wrote its points file (a running chunk may lack its t60t or growth files)"""
    import glob as _g
    return len(_g.glob(os.path.join(os.path.dirname(st), 'points_*' + st.split('.')[-1] + '.json'))) > 0


def finished(r, noise):
    return 'pass_rec' in r and 'grow_prod' in r and 'grow_rec' in r and (noise != 'SD6' or 'pass_D' in r)


# first tries
st0 = [x for x in P.stems_of(g0) if done_stem(x)]
noise = P.noise_of(st0[0])
ch0, flags, nrows, nr, nt0 = [], [], 0, 0, 0
for st in st0:
    r = T.load_chunk({'tag': st, 'out': st}, noise)
    if not finished(r, noise):
        continue
    cache = st + '.cpiflags.npy'
    if os.path.exists(cache):
        fl = np.load(cache)
    else:
        if time.time() - T0 > BUDGET:
            print('time budget reached, rerun to continue (flags cached so far)'); sys.exit(2)
        f = st + '.jsonl.gz' if os.path.exists(st + '.jsonl.gz') else st + '.jsonl'
        op = gzip.open if f.endswith('.gz') else open
        fl = []
        with op(f, 'rt') as fh:
            for line in fh:
                d = json.loads(line)
                if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                    fl.append(any(x in cpi for x in d['det']))
        fl = np.array(fl, bool)
        np.save(cache, fl)
    flags.append(fl); nrows += len(fl); nr += int(fl.sum()); nt0 += r['n_total']
    ch0.append(r)
f = nr / nrows
arm = ('grow', 'CA')
s0, b0, ids = T.arm_arrays(ch0, arm)
ci, rid = ids // 10 ** 7, ids % 10 ** 7
keep = np.array([not flags[c][i] for c, i in zip(ci, rid)], bool)
s0, b0 = s0[keep], np.clip(b0[keep], 0, None)
N0ok = nt0 * (1 - f)
# retries
st1 = [x for x in P.stems_of(g1) if done_stem(x)]
ch1, nt1, nc1 = [], 0, 0
for st in st1:
    r = T.load_chunk({'tag': st, 'out': st}, noise)
    if not finished(r, noise):
        continue
    ch1.append(r); nt1 += r['n_total']; nc1 += int(r.get('vol', {}).get('n_cprep', 0))
s1, b1, _ = T.arm_arrays(ch1, arm)
b1 = np.clip(b1, 0, None)
N1ok = nt1 - nc1
# mixture
w0, w1 = (1 - f) / N0ok, f / N1ok
s = np.concatenate([s0, s1]); b = np.concatenate([b0, b1])
w = np.concatenate([np.full(len(s0), w0), np.full(len(s1), w1)])
src = np.concatenate([np.zeros(len(s0), int), np.ones(len(s1), int)])
fin = np.isfinite(s); s, b, w, src = s[fin], b[fin], w[fin], src[fin]
o = np.argsort(s, kind='stable'); s, b, w, src = s[o], b[o], w[o], src[o]
Y = np.cumsum(w); PP = np.cumsum(w * b) / Y
k0 = np.cumsum((b > 1e-6) & (src == 0)); k1 = np.cumsum((b > 1e-6) & (src == 1))
res = dict(noise=noise, f_restart=f, first=dict(chunks=len(ch0), n_total=nt0, N_ok=N0ok), retry=dict(chunks=len(ch1), n_total=nt1,
           n_cprep=nc1), Ymax=float(Y[-1]), y_at_p=[], tests=[])
for t in (1e-5, 3e-6, 1e-6, 3e-7):
    ok = np.flatnonzero(PP <= t)
    if len(ok):
        j = ok[-1]
        res['y_at_p'].append(dict(target=t, Y=float(Y[j]), P=float(PP[j]), k_first=int(k0[j]), k_retry=int(k1[j])))
res['p_at_y'] = []
for yt in (0.2, 0.25, 0.3, 0.35, 0.4):
    j = int(np.searchsorted(Y, yt))
    if j < len(Y):
        res['p_at_y'].append(dict(Y=float(Y[j]), P=float(PP[j]), k_first=int(k0[j]), k_retry=int(k1[j])))
o0 = np.argsort(s0, kind='stable'); o1 = np.argsort(s1, kind='stable')
bb0 = b0[o0] > 1e-6; bb1 = b1[o1] > 1e-6
res['ymax_cond_first'] = float(np.isfinite(s0).sum() / N0ok); res['ymax_cond_retry'] = float(np.isfinite(s1).sum() / N1ok)
for Yc in (0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2):
    n0 = int(np.ceil(Yc * N0ok)); n1 = int(np.ceil(Yc * N1ok))
    if n0 <= len(s0) and n1 <= len(s1) and np.isfinite(s0[o0][n0 - 1]) and np.isfinite(s1[o1][n1 - 1]):
        k0_, k1_ = int(bb0[:n0].sum()), int(bb1[:n1].sum())
        pv = binomtest(k1_, k0_ + k1_, n1 / (n0 + n1)).pvalue if k0_ + k1_ else 1.0
        res['tests'].append(dict(Yc=Yc, k_first=k0_, n_first=n0, k_retry=k1_, n_retry=n1, p=pv))
json.dump(res, open(out_f, 'w'), indent=1)
print('f_restart %.4f  first %d chunks (N_ok %.0f)  retry %d chunks (N_ok %d)  cond Ymax first %.4f retry %.4f' % (
    f, len(ch0), N0ok, len(ch1), N1ok, res['ymax_cond_first'], res['ymax_cond_retry']))
print('tests: ' + ' | '.join('Yc%.2f %d/%d vs %d/%d p=%.2g' % (t['Yc'], t['k_first'], t['n_first'], t['k_retry'], t['n_retry'], t['p'])
                             for t in res['tests']))
print('mixture grow:ZM+C Ymax %.4f ' % res['Ymax'] + ' '.join('Y@%g=%.4f(k %d+%d)' % (e['target'], e['Y'], e['k_first'], e['k_retry'])
                                                              for e in res['y_at_p']))
print('P at Y: ' + ' '.join('Y%.3f P %.2e (k %d+%d)' % (e['Y'], e['P'], e['k_first'], e['k_retry']) for e in res['p_at_y']))
