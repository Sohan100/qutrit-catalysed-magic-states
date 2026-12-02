"""LADDER exact: the production acceptance and decoding of root/tmp/claude-0/scratch/t60t.py, applied to engine shots.

Same calls as t60t (SoftAnalyzer policy tl2s, rejw layers, X sector LiftGap2 'lift2' with tref g1, lam_soft q,
rej_mode mark; Z sector LiftGap2 plus the catalyst transients of post/transient.py, kappa 0.2, scale 1). The only
difference: t60t fits the transient prior f1 on the accepted shots of its own chunk. Our shots are fault-enumeration
shots, so we load f1 from a production chunk instead (fit_f1 below writes it).

    D = Dec(pir, q, f1_json)
    res = D.run(rows)      # rows: engine shot dicts (multi or direct). Returns dict of arrays over rows:
                           # ok (tl2s accepted), gX, gZ, g (min), F, a, b
"""
import json, math, os, sys
import numpy as np

BASE = '@QCAT_ROOT@'
ROOT = BASE + '/root/home/claude/work/protosim'
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from post.soft import SoftAnalyzer  # noqa: E402
from post.liftgap import LiftGap2  # noqa: E402
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from post.mirror import decode_gap  # noqa: E402


class Dec:
    def __init__(self, pir, q, f1_json=None):
        cwd = os.getcwd()
        os.chdir(ROOT)
        try:
            self.A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q,
                                  rej_mode='mark')
            self.mX, self.mZ = self.A.m['X'], self.A.m['Z']
            self.lgX = self.mX.ilp
            self.lgZ = LiftGap2(self.mZ, drop_dets=self.mZ.flag_cols)
            self.TE = TransientExtras(pir, self.lgZ, self.mZ, q, kappa=0.2, scale=1.0)
        finally:
            os.chdir(cwd)
        if f1_json:
            d = json.load(open(f1_json))
            self.TE.n_fit = d['n_fit']
            self.TE.f1 = {}
            for k, v in d['f1']:
                key = (k[0][0], tuple(k[0][1])) if isinstance(k[0], list) else k[0]
                self.TE.f1[(key, k[1])] = v

    def load_rows(self, rows):
        A = self.A
        keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        S = len(keep)
        D = np.zeros((S, A.ndet), dtype=np.uint8)
        nd = len(A.outer['data_ids'])
        fx = np.zeros((S, nd), dtype=np.uint8)
        fz = np.zeros_like(fx)
        psi = np.zeros((S, 2), dtype=complex)
        ok = np.zeros(S, dtype=bool)
        for i, d in enumerate(keep):
            for j in d.get('det', []):
                D[i, j] = 1
            fx[i] = [int(ch) for ch in d['fx']]
            fz[i] = [int(ch) for ch in d['fz']]
            p = d['psi']
            psi[i] = [p[0] + 1j * p[1], p[2] + 1j * p[3]]
            ok[i] = d.get('fs0') == 1 and d.get('lam') == 1
        ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
        fin = [d['fin'] for d in keep]
        if S:
            lam, syn0 = A.catfinal.decode(fin, correct=False)
            ok = (lam == 1) & syn0 & A.cser.accept_matrix2(D) & ~(D[:, ps].any(axis=1))
        return keep, D, fx, fz, psi, ok

    def fit_f1(self, rows, path):
        """Production fit: f1 from the tl2s-accepted shots of a production chunk (as t60t does per chunk)."""
        keep, D, fx, fz, psi, ok = self.load_rows(rows)
        self.TE.fit(D[ok])
        out = dict(n_fit=self.TE.n_fit, f1=[[[list(k[0]) if isinstance(k[0], tuple) else k[0], k[1]], v]
                                            for k, v in self.TE.f1.items()])
        json.dump(out, open(path, 'w'), default=lambda o: list(o) if isinstance(o, tuple) else o)

    def run(self, rows, decode_all=False):
        """Returns per kept row: idx into rows, ok, and for decoded rows gX, gZ, g, F, a, b, pwX, pwZ."""
        keep, D, fx, fz, psi, ok = self.load_rows(rows)
        S = len(keep)
        sel = np.arange(S) if decode_all else np.flatnonzero(ok)
        out = dict(n=S, ok=ok, sel=sel)
        if len(sel) == 0:
            for k in ('gX', 'gZ', 'g', 'F', 'a', 'b', 'pwX', 'pwZ'):
                out[k] = np.zeros(0)
            return keep, out
        A = self.A
        Ds = D[sel]
        # as SoftAnalyzer.decode: flag columns zeroed, X sector by LiftGap2 (lift2), Z sector by matching (decode_gap)
        sXa = self.mX.syndromes(Ds)
        sZa = self.mZ.syndromes(Ds)
        if self.mX.flag_cols:
            sXa[:, self.mX.flag_cols] = 0
        if self.mZ.flag_cols:
            sZa[:, self.mZ.flag_cols] = 0
        pX, gX = self.lgX.decode(sXa)
        pZA, _ = decode_gap(self.mZ, sZa)
        # as t60t: raw syndromes for the soft X weights and the Z sector with transients
        sX = self.mX.syndromes(Ds)
        sZ = self.mZ.syndromes(Ds)
        _, pwX = self.lgX.soft_decode(sX)
        pZ0, _ = self.lgZ.decode(sZ)
        exs = [self.TE.extras(Ds[i]) for i in range(len(sel))]
        Xz = rows_for(self.lgZ, sZ)
        pZ, gZ, pwZ = decode_with_extras(self.lgZ, Xz, exs)
        # t60t forms b = b0 ^ pZ0 ^ pZ, where b0 carries the matching prediction pZA of SoftAnalyzer.decode. We keep
        # that on purpose so that our failures are the production failures
        a = (fx[sel][:, A.zbar_pos].sum(axis=1) % 2) ^ pX
        b = (fz[sel][:, A.xbar_pos].sum(axis=1) % 2) ^ pZA ^ pZ0 ^ pZ
        F = fidelity(psi[sel], a, b)
        out.update(gX=gX, gZ=gZ, g=np.minimum(gX, gZ), F=F, a=a, b=b, pwX=pwX, pwZ=pwZ)
        return keep, out


if __name__ == '__main__':
    # python3 dec.py fit <pir> <q> <production shots.jsonl(.gz)> <f1 out json>
    # python3 dec.py run <pir> <q> <f1 json> <shots jsonl> <out npz>
    import gzip
    cmd = sys.argv[1]
    if cmd == 'fit':
        pir, q, shots, outp = sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
        op = gzip.open if shots.endswith('.gz') else open
        rows = [json.loads(l) for l in op(shots, 'rt')]
        D = Dec(pir, q)
        D.fit_f1(rows, outp)
        print('f1 fitted on', D.TE.n_fit, 'accepted shots of', len(rows), '->', outp)
    elif cmd == 'run':
        pir, q, f1, shots, outp = sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6]
        op = gzip.open if shots.endswith('.gz') else open
        rows = [json.loads(l) for l in op(shots, 'rt')]
        D = Dec(pir, q, f1)
        keep, r = D.run(rows)
        np.savez(outp, **{k: v for k, v in r.items() if k != 'n'})
        print('rows', len(rows), 'kept', r['n'], 'accepted', int(r['ok'].sum()),
              'fail', int(np.sum(1 - r['F'] > 1e-6)))
