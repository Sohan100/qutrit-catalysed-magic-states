# Single-fault census of the Steane catalyst posterior (agent R2J_steane): engine `single` mode output (dump=1, one
# fault per shot), every shot that the qudit rule rejects and the posterior recovers (est_cat < CAP, lambda2 = 1) is
# decoded as in cand3.py; a recovered shot with F < 1 at est <= cut breaks the circuit-level fault distance.
#   python cand3s.py pir single.jsonl mu.json LAMQ out.json [CAP]
import sys, os, time, json, math, itertools, faulthandler
faulthandler.enable()
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTO)
sys.path.insert(0, os.getcwd())
sys.path.insert(0, HERE)
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import decode_with_extras, rows_for
from post.decoders import fidelity
from steanepost2 import SteanePost
from cand3 import fin_table


def rows(fn):
    with open(fn) as fh:
        for l in fh:
            l = l.strip()
            if not l:
                continue
            try:
                d = json.loads(l)
            except json.JSONDecodeError:
                d = json.loads(l + '}')
            s = d.get('shot', d)
            if s.get('st') not in ('accepted', 'completed') or 'fin' not in s:
                continue
            yield s, (d.get('loc'), d.get('k'), d.get('op'), d.get('tick'))


def main():
    pir, fn, muf, LAMQ, out = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5]
    CAP = float(sys.argv[6]) if len(sys.argv) > 6 else 0.05
    t0 = time.time()
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
    mX, mZ = A.m['X'], A.m['Z']
    lgX = mX.ilp
    lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
    M = SteanePost(pir, lgZ, mZ, LAMQ)
    mu = json.load(open(muf))
    M.set_mu({s: np.array(mu[s]) for s in 'XZ'})
    qr = M.SL.qr
    tab = fin_table(qr.HX)
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    nout = len(A.outer['data_ids'])
    stats = dict(rows=0, prod_ok=0, rule_rej=0, lam2_bad=0, recovered=0, bad=[], hist_est={})
    blk = []

    def flush(blk):
        S = len(blk)
        D = np.zeros((S, A.ndet), dtype=np.uint8)
        fx = np.zeros((S, nout), dtype=np.uint8); fz = np.zeros_like(fx)
        psi = np.zeros((S, 2), dtype=complex)
        fin = []
        for i, (s, meta) in enumerate(blk):
            if s.get('det'):
                D[i, s['det']] = 1
            fx[i] = [int(c) for c in s['fx']]; fz[i] = [int(c) for c in s['fz']]
            p = s['psi']; psi[i] = [p[0] + 1j * p[1], p[2] + 1j * p[3]]
            fin.append(s['fin'])
        psok = ~D[:, ps].any(axis=1)
        catok, Mfin = qr.accept(D, fin)
        lam = qr.lam(Mfin)
        ok = psok & catok & (lam == 1)
        stats['rows'] += S; stats['prod_ok'] += int(ok.sum())
        C = M.SL.codes(D)
        Mr = np.array([[int(ch) for ch in s] for s in fin], dtype=np.int64)
        Syn = (Mr @ qr.HX.T) % 3
        rec, infos, posts = [], [], []
        for i in np.flatnonzero(psok & ~catok):
            stats['rule_rej'] += 1
            e = tab[tuple(Syn[i])]
            if int(((Mr[i] - e) % 3) @ qr.xL % 3) != 1:
                stats['lam2_bad'] += 1
                continue
            info, post = M.explain({'X': C['X'][i], 'Z': C['Z'][i]})
            if info['est_cat'] >= CAP:
                continue
            rec.append(int(i)); infos.append(info); posts.append(post)
        if not rec:
            return
        rec = np.array(rec)
        stats['recovered'] += len(rec)
        exs = [M.extras(p) for p in posts]
        sh = dict(D=D[rec], fx=fx[rec], fz=fz[rec], psi=psi[rec], ok=np.ones(len(rec), bool))
        dec = A.decode(sh, only=np.ones(len(rec), bool))
        sX = mX.syndromes(D[rec]); sZ = mZ.syndromes(D[rec])
        _, pwX = lgX.soft_decode(sX)
        pZ, gZ, pwZ = decode_with_extras(lgZ, rows_for(lgZ, sZ), exs)
        b = (fz[rec][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
        F = fidelity(psi[rec], dec['a'], b)
        est = 0.75 * pwX + pwZ + np.array([x['est_cat'] for x in infos])
        for t in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, CAP):
            h = stats['hist_est'].setdefault('%.0e' % t, [0, 0])
            h[0] += int((est <= t).sum()); h[1] += int(((est <= t) & (F < 1 - 1e-6)).sum())
        for k in np.flatnonzero(F < 1 - 1e-6):
            i = rec[k]
            stats['bad'].append(dict(est=float(est[k]), F=float(F[k]), est_cat=float(infos[k]['est_cat']), meta=blk[i][1],
                                     det=blk[i][0].get('det', [])[:60], fin=fin[i]))

    for s, meta in rows(fn):
        blk.append((s, meta))
        if len(blk) >= 20000:
            flush(blk); blk = []
            print('%d rows, recovered %d (%.0fs)' % (stats['rows'], stats['recovered'], time.time() - t0), flush=True)
    if blk:
        flush(blk)
    stats['seconds'] = time.time() - t0
    json.dump(stats, open(out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in stats.items() if k != 'bad'}))
    print('bad recovered shots: %d; lowest est %s' % (len(stats['bad']), sorted(b['est'] for b in stats['bad'])[:5]))


if __name__ == '__main__':
    main()
