"""Review of the LADDER scoring: rebuild cells from the raw chunks (npz + engine.json) older than the snapshot,
with our own code, and audit the chunk inventory (missing, duplicate, wrong q, duplicate content)."""
import os, json, math, hashlib, sys, time
import numpy as np

L = '@QCAT_ROOT@/studies/LADDER'
OUT = L + '/out'
SNAP = L + '/review_fits/snapshot'
RES = L + '/review_fits/res'
os.makedirs(RES, exist_ok=True)
TAKEN = os.path.getmtime(SNAP + '/TAKEN')
ANAJ = os.path.getmtime(OUT + '/ana.json')
CUTOFF = min(TAKEN, ANAJ)
A = json.load(open(SNAP + '/ana.json'))
UC = (0.5, 1, 1.5, 2, 2.5, 3, 4, 5)
FAIL = 1e-6
print('cutoff', time.strftime('%F %T', time.localtime(CUTOFF)), 'taken', time.strftime('%F %T', time.localtime(TAKEN)),
      'out/ana.json', time.strftime('%F %T', time.localtime(ANAJ)))


def qrule(noise, p):
    return (9e-5 if noise == 'SD6' else 1.4e-5) * p / 1e-3


# ---------- inventory of every folder
inv = {}
seen_seed = {}
odd = []
for d in sorted(os.listdir(OUT)):
    W = OUT + '/' + d
    if not os.path.isdir(W):
        continue
    try:
        name, noise, ps = d.rsplit('_', 2); p = float(ps)
    except ValueError:
        odd.append(d); continue
    if noise not in ('SD6', 'SI1000'):
        odd.append(d)
    stems = {}
    for f in os.listdir(W):
        if f.endswith('.engine.json'):
            stems.setdefault(f[:-len('.engine.json')], {})['ej'] = f
        elif '.jsonl.q' in f and f.endswith('.npz'):
            st, q = f.split('.jsonl.q'); q = q[:-4]
            stems.setdefault(st, {}).setdefault('npz', []).append((q, f))
    rec = dict(name=name, noise=noise, p=p, stems=len(stems), multi_npz=[], badq=[], npz_no_ej=[], ej_no_npz=[],
               dup_seed=[], sel=[], late=[], odd_stem=[])
    seeds = {}
    for st, s in stems.items():
        try:
            seed = int(st.rsplit('.s', 1)[1])
        except Exception:
            seed = None
        if not st.startswith(d + '.s'):
            rec['odd_stem'].append(st)
        seeds.setdefault(seed, []).append(st)
        seen_seed.setdefault(seed, []).append(d)
        npz = s.get('npz', [])
        if len(npz) > 1:
            rec['multi_npz'].append(st)
        for q, f in npz:
            if abs(float(q) / qrule(noise, p) - 1) > 1e-3:
                rec['badq'].append(f)
        if npz and 'ej' not in s:
            rec['npz_no_ej'].append(st)
        if 'ej' in s and not npz:
            rec['ej_no_npz'].append(st)
        if 'ej' in s and npz:
            t = max(os.path.getmtime(W + '/' + s['ej']), max(os.path.getmtime(W + '/' + f) for q, f in npz))
            (rec['sel'] if t < CUTOFF else rec['late']).append((t, st, s['ej'], [f for q, f in npz]))
    rec['dup_seed'] = [k for k, v in seeds.items() if len(v) > 1]
    rec['sel'].sort(); rec['late'].sort()
    a = A.get(d)
    rec['snap_chunks'] = a['chunks'] if a else None
    rec['snap_N'] = a['N'] if a else None
    rec['n_sel'] = len(rec['sel']); rec['n_late'] = len(rec['late'])
    inv[d] = rec

print('odd folders', odd)
nd = 0
for d, r in inv.items():
    flag = []
    if r['multi_npz']: flag.append('multi_npz %d' % len(r['multi_npz']))
    if r['badq']: flag.append('badq %s' % r['badq'][:2])
    if r['npz_no_ej']: flag.append('npz_no_ej %d' % len(r['npz_no_ej']))
    if r['ej_no_npz']: flag.append('ej_no_npz %d' % len(r['ej_no_npz']))
    if r['dup_seed']: flag.append('dup_seed %s' % r['dup_seed'][:3])
    if r['odd_stem']: flag.append('odd_stem %s' % r['odd_stem'][:2])
    if r['snap_chunks'] != r['n_sel']: flag.append('snap %s vs older-than-cutoff %d' % (r['snap_chunks'], r['n_sel']))
    if flag:
        nd += 1
        print('FLAG', d, '; '.join(flag), '| late', r['n_late'])
print('folders', len(inv), 'flagged', nd)
share = {}
for seed, ds in seen_seed.items():
    if len(ds) > 1:
        key = tuple(sorted(set(x.rsplit('_', 1)[0] for x in ds)))
        share[key] = share.get(key, 0) + 1
print('seeds used in more than one folder, by point and noise:', sorted(share.items(), key=lambda kv: -kv[1])[:12])

# ---------- rebuild cells
CELLS = []
for nm in ('o5c33', 'o5c33_ce', 'o7c33', 'o9c33'):
    for p in ('0.0002', '0.0005', '0.001', '0.002', '0.003'):
        CELLS.append('%s_SD6_%s' % (nm, p))
CELLS += ['o7c53_SD6_0.0005', 'o7c53_g5_SD6_0.002', 'o7c33_SI1000_0.001', 'o5c33_SI1000_0.001', 'o9c33_SI1000_0.002',
          'o5c33_SI1000_0.0005']
if len(sys.argv) > 1:
    CELLS = sys.argv[1:]
CELLS = [c for c in CELLS if c in inv]
EDGES = np.arange(0, 130.0001, 0.01)
out = {}
allhash = {}
for d in CELLS:
    r = inv[d]
    W = OUT + '/' + d
    p, noise = r['p'], r['noise']
    sel = r['sel']
    if r['snap_chunks'] is not None and len(sel) > r['snap_chunks']:
        sel = sel[:r['snap_chunks']]
    N = 0; comp = 0
    gs, Fs, gxs, gzs = [], [], [], []
    perchunk = []
    for t, st, ej, npzs in sel:
        e = json.load(open(W + '/' + ej))['agg']
        z = np.load(W + '/' + sorted(npzs)[0])
        gX, gZ, F = z['gX'], z['gZ'], z['F']
        h = hashlib.md5(gX.tobytes() + gZ.tobytes()).hexdigest()
        allhash.setdefault(h, []).append(st)
        N += e['shots']; comp += e['counts']['completed']
        if len(F) > e['counts']['completed']:
            print('MORE KEPT THAN COMPLETED', st)
        perchunk.append((e['shots'], len(F)))
        gs.append(np.minimum(gX, gZ)); Fs.append(F); gxs.append(gX); gzs.append(gZ)
    g = np.concatenate(gs); F = np.concatenate(Fs); gX = np.concatenate(gxs); gZ = np.concatenate(gzs)
    del gs, Fs, gxs, gzs
    inf = 1 - F
    fail = inf > FAIL
    unit = 10 * math.log10(1 / p)
    rows = {}
    for u in (0,) + UC:
        G = u * unit
        acc = g >= G
        n = int(acc.sum()); k = int((fail & acc).sum())
        kq = int((fail & acc & (np.abs(F - 0.25) < 1e-6)).sum())
        kh = int((fail & acc & (np.abs(F - 0.5) < 1e-6)).sum())
        k0 = int((fail & acc & (F < 1e-6)).sum())
        S = float(inf[acc].sum()); S2 = float((inf[acc] ** 2).sum())
        Sf = float(inf[acc & fail].sum())
        dmin = float(np.min(np.abs(g - G))) if len(g) else None
        rows['%g' % u] = dict(G=G, n=n, k=k, kq=kq, kh=kh, k0=k0, P=S / n if n else None, S=S, S2=S2, Sfail=Sf,
                              mindist=dmin, ties=int((g == G).sum()), near1e6=int((np.abs(g - G) < 1e-6).sum()),
                              n_strict=int((g > G).sum()))
    chunk_n = np.array(perchunk, float)
    Y = len(g) / N
    disp = float(np.sum((chunk_n[:, 1] - chunk_n[:, 0] * Y) ** 2 / (chunk_n[:, 0] * Y * (1 - Y)))) if len(chunk_n) > 1 else None
    hk, _ = np.histogram(np.clip(g, 0, 129.99), EDGES)
    fl = np.where(fail)[0]
    out[d] = dict(name=r['name'], noise=noise, p=p, N=int(N), completed=int(comp), chunks=len(sel), kept=int(len(g)),
                  Ymax=Y, nan_g=int(np.isnan(g).sum()), nan_F=int(np.isnan(F).sum()), neg_g=int((g < 0).sum()),
                  F_gt1=int((F > 1 + 1e-9).sum()), F_lt0=int((F < -1e-9).sum()), zero_g=int((g == 0).sum()),
                  zero_frac=float((g == 0).mean()), gmax=float(np.nanmax(g)),
                  tiny_inf=int(((inf > 0) & (inf <= FAIL)).sum()), tiny_inf_sum=float(inf[(inf > 0) & (inf <= FAIL)].sum()),
                  near_thr=int(((inf > 1e-7) & (inf < 1e-4)).sum()),
                  rows=rows, disp_chi2=disp, disp_dof=len(chunk_n) - 1, hist_kept=hk.tolist(),
                  fails=[[float(g[i]), float(gX[i]), float(gZ[i]), float(F[i])] for i in fl])
    a = A.get(d)
    msg = []
    if a:
        msg.append('N %d/%d chunks %d/%d Ymax %.6f/%.6f' % (N, a['N'], len(sel), a['chunks'], Y, a['db'][0]['Y']))
        for j, u in enumerate(UC):
            if u in (1, 2):
                s = a['units'][j]; m = rows['%g' % u]
                same = (s['n'] == m['n'] and s['k'] == m['k'] and abs((s['P'] or 0) - (m['P'] or 0)) <= 1e-9 * abs(s['P'] or 0) + 1e-15)
                msg.append('u%g n %d/%d k %d/%d P %.4g/%.4g kh %d/%d %s' % (u, m['n'], s['n'], m['k'], s['k'], m['P'] or 0,
                           s['P'] or 0, m['kh'], s.get('kh', -1), 'OK' if same else 'DIFF'))
    print(d, ' | '.join(msg), '| nan', out[d]['nan_g'], 'zero_g %.4f' % out[d]['zero_frac'], 'ties u1/u2',
          rows['1']['ties'], rows['2']['ties'], 'mind %.2e %.2e' % (rows['1']['mindist'], rows['2']['mindist']),
          'disp %.1f/%d' % (disp or 0, len(chunk_n) - 1))
    sys.stdout.flush()
dups = {h: v for h, v in allhash.items() if len(v) > 1}
print('duplicate chunk content:', len(dups), list(dups.values())[:5])
invs = {}
for d, r in inv.items():
    x = {k: v for k, v in r.items() if k not in ('sel', 'late')}
    x['sel'] = [s[1] for s in r['sel']]
    x['late'] = [(time.strftime('%T', time.localtime(s[0])), s[1]) for s in r['late']]
    invs[d] = x
tag = 'rebuild' if len(sys.argv) == 1 else 'rebuild_extra'
json.dump(dict(inv=invs, cells=out, cutoff=CUTOFF), open(RES + '/%s.json' % tag, 'w'))
print('done')
