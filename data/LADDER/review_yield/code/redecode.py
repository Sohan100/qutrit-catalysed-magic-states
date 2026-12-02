"""Check 4 of the yield review: re-decode a random sample of accepted single-fault shots as t60t.py does.

    python3 redecode.py <name> <noise> <n_sample> <rng_seed> <production chunk .jsonl.gz>

1. reservoir-sample n accepted single-fault shots from census/res/<name>_<noise>.acc.jsonl.gz (numpy RNG, not an
   engine seed)
2. SoftAnalyzer as in lrun.sh/t60t.py at p = 1e-3 (q = 9e-5 SD6), load, every sampled shot must be accepted
3. TransientExtras fitted exactly as t60t does, on the accepted shots of one production chunk (TE.fit(Dok))
4. X sector from A.decode (LiftGap2), Z sector LiftGap2 with the extras, bz = b0 ^ pZ0 ^ pZ as in t60t, F = fidelity
Also: F without transients (A.decode), the Z decision fz.xbar ^ pZ without the b0 ^ pZ0 step, and the census f1.
Writes review_yield/redecode_<name>_<noise>.json."""
import gzip, json, math, os, sys, time
import numpy as np

BASE = '@QCAT_ROOT@'
P = BASE + '/root/home/claude/work/protosim'
R = BASE + '/data/LADDER/review_yield'
CEN = BASE + '/data/LADDER/census'
os.chdir(P)
sys.path.insert(0, P)
from post.soft import SoftAnalyzer  # noqa: E402
from post.liftgap import LiftGap2  # noqa: E402
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for  # noqa: E402
from post.decoders import fidelity  # noqa: E402

name, noise, nsamp, rseed, chunk = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
Q0 = {'SD6': 9e-5, 'SI1000': 1.4e-5}
q = Q0[noise]
pir = '%s/data/LADDER/pir/%s/%s_%s_0.001.pir' % (BASE, name, name, noise)
t0 = time.time()
rng = np.random.default_rng(rseed)
res_lines, heads = [], []
n = 0
with gzip.open('%s/res/%s_%s.acc.jsonl.gz' % (CEN, name, noise), 'rt') as fh:
    for line in fh:
        l, k, s = line.split(' ', 2)
        if len(res_lines) < nsamp:
            res_lines.append(s.rstrip('\n')); heads.append((int(l), int(k)))
        else:
            j = rng.integers(0, n + 1)
            if j < nsamp:
                res_lines[j] = s.rstrip('\n'); heads[j] = (int(l), int(k))
        n += 1
print('%d accepted single-fault shots in the file, sampled %d' % (n, len(res_lines)), flush=True)
fz_ = np.load('%s/res/%s_%s.faults.npz' % (CEN, name, noise))
acc_census = {(int(l), int(k)): int(r) for l, k, r in zip(fz_['loc'], fz_['k'], fz_['nrej'])}
ops = {(int(l), int(k)): str(o) for l, k, o in zip(fz_['loc'], fz_['k'], fz_['op'])}

A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
TE = TransientExtras(pir, lgZ, mZ, q, kappa=0.2, scale=1.0)

# production f1: TE.fit on the accepted shots of one production chunk (as t60t does for that chunk)
tmpc = R + '/tmp_chunk.jsonl'
with gzip.open(chunk, 'rt') as fi, open(tmpc, 'w') as fo:
    for line in fi:
        fo.write(line)
shc = A.load(tmpc)
os.remove(tmpc)
Dc = shc['D'][shc['ok']]
TE.fit(Dc)
f1_prod = dict(TE.f1)
print('production chunk %s: %d rows, %d accepted, f1 fitted (n_fit %d)' % (os.path.basename(chunk), shc['rows'],
      len(Dc), TE.n_fit), flush=True)

tmp = R + '/tmp_redecode.jsonl'
with open(tmp, 'w') as fh:
    fh.write('\n'.join(res_lines) + '\n')
sh = A.load(tmp)
os.remove(tmp)
ok = sh['ok']
print('reload: %d of %d accepted' % (ok.sum(), len(ok)), flush=True)
idx = np.flatnonzero(ok)
dec = A.decode(sh, only=ok)
Dok = sh['D'][idx]
sZ = mZ.syndromes(Dok)
pZ0, gZ0 = lgZ.decode(sZ)
Xz = rows_for(lgZ, sZ)
a = dec['a'][idx]; b0 = dec['b'][idx]; F0 = dec['F'][idx]
match_pred = dec['b'][idx] ^ (sh['fz'][idx][:, A.xbar_pos].sum(axis=1) % 2)
out = dict(name=name, noise=noise, n_file=n, n_sample=len(res_lines), rng_seed=rseed, n_reaccepted=int(ok.sum()),
           census_nrej_of_sampled=int(sum(acc_census[h] for h in heads)), chunk=chunk, n_fit=int(TE.n_fit),
           n_matching_vs_lift2_disagree=int((match_pred != pZ0).sum()),
           ops_sampled={o: sum(1 for h in heads if ops[h] == o) for o in sorted(set(ops[h] for h in heads))})
# census-style f1 (first-order rate-weighted frequency) is not rebuilt here; we scan the production f1 by 0.1, 1, 10
for lab, scale in (('prod', 1.0), ('prod_x0.1', 0.1), ('prod_x10', 10.0)):
    TE.f1 = {kk: v * scale for kk, v in f1_prod.items()}
    exs = [TE.extras(Dok[i]) for i in range(len(idx))]
    pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
    bz = b0 ^ pZ0 ^ pZ
    F = fidelity(sh['psi'][idx], a, bz)
    bz2 = (sh['fz'][idx][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
    F2 = fidelity(sh['psi'][idx], a, bz2)
    inf, inf2 = 1 - F, 1 - F2
    out[lab] = dict(n_with_extras=int(sum(1 for e in exs if e)), n_fail=int((inf > 1e-6).sum()),
                    max_infid=float(inf.max()), n_fail_direct_bz=int((inf2 > 1e-6).sum()),
                    max_infid_direct_bz=float(inf2.max()), n_Z_changed=int((pZ != pZ0).sum()),
                    gX_min=float(dec['gX'][idx].min()), gZ_min=float(gZ.min()),
                    gmin_hist={str(g): int((np.minimum(dec['gX'][idx], gZ) >= g).sum()) for g in (0, 10, 20, 30, 40, 60)})
inf0 = 1 - F0
out['no_transients'] = dict(n_fail=int((inf0 > 1e-6).sum()), max_infid=float(inf0.max()))
out['F_strict_engine_min'] = float(min(json.loads(s).get('F', 1) for s in res_lines))
out['seconds'] = time.time() - t0
json.dump(out, open('%s/redecode_%s_%s.json' % (R, name, noise), 'w'), indent=1)
print(json.dumps(out, indent=1))
