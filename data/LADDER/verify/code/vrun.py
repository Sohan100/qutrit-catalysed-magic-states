"""Engine runs and production decoding for the verification (verify/, Oct 25 2026).

Engine: the production binary data/R12R_rtcorr/engine/protosim_r12, never the exact agent's protosim_x.
Fault sets are run with `direct forcemulti=<file> per=<n>` on a copy of the circuit whose noise rates are all 0, so the
only faults are the listed ones (the same thing as `trace` with n seeds, in one process). `vcheck_trace` compares that
with `trace` on a few sets.

Decoding: the calls of root/tmp/claude-0/scratch/t60t.py (SoftAnalyzer tl2s, LiftGap2 in both sectors, transient
extras), with the transient frequencies f1 fitted once on one production chunk of the same circuit (t60t fits them on
the chunk it decodes). Written from t60t.py, not from exact/code/dec.py.
"""
import gzip
import json
import os
import subprocess
import sys

import numpy as np

BASE = '@QCAT_ROOT@'
PROTO = BASE + '/root/home/claude/work/protosim'
ENGINE = BASE + '/data/R12R_rtcorr/engine/protosim_r12'
VER = BASE + '/data/LADDER/verify'
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from vpir import Pir  # noqa: E402

QPRIOR = {'SD6': 9e-05, 'SI1000': 1.4e-05}   # at p = 1e-3 (NOTES.md)


def pir_path(name, noise='SD6', p='0.001'):
    return '%s/data/LADDER/pir/%s/%s_%s_%s.pir' % (BASE, name, name, noise, p)


def zero_pir(src):
    """Copy of src with all noise rates 0, in verify/pir/<dir>/, with links to the files the circuit references."""
    d = os.path.basename(os.path.dirname(src))
    dst_dir = '%s/pir/%s' % (VER, d)
    os.makedirs(dst_dir, exist_ok=True)
    dst = '%s/%s' % (dst_dir, os.path.basename(src).replace('.pir', '.zero.pir'))
    if not os.path.exists(dst):
        Pir(src).zero_copy(dst)
    for f in os.listdir(os.path.dirname(src)):
        if f.endswith('.json') and not os.path.exists(os.path.join(dst_dir, f)):
            os.symlink(os.path.join(os.path.dirname(src), f), os.path.join(dst_dir, f))
    return dst


def write_lists(path, lists):
    """lists: list of fault lists, each a list of fault-file lines ('@loc x z ...')."""
    with open(path, 'w') as f:
        for j, fl in enumerate(lists):
            if j:
                f.write('%\n')
            for line in fl:
                f.write(line + '\n')


def run_multi(src_pir, lists, per, seed, tag, abort=1):
    """Runs every fault list `per` times (different random ideal outcomes). Returns the shots jsonl path."""
    zp = zero_pir(src_pir)
    lp = '%s/runs/%s.lists' % (VER, tag)
    out = '%s/runs/%s.jsonl' % (VER, tag)
    write_lists(lp, lists)
    n = len(lists) * per
    cmd = [ENGINE, zp, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=%d' % abort, 'outall=1',
           'forcemulti=' + lp, 'per=%d' % per, 'out=' + out]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if r.returncode != 0:
        raise RuntimeError('engine failed: %s\n%s' % (' '.join(cmd), r.stderr[-2000:]))
    with open('%s/runs/%s.engine.json' % (VER, tag), 'w') as f:
        f.write(r.stdout)
    return out


def run_trace(src_pir, faults, seed, tag):
    zp = zero_pir(src_pir)
    fp = '%s/runs/%s.flt' % (VER, tag)
    with open(fp, 'w') as f:
        f.write('\n'.join(faults) + '\n')
    r = subprocess.run([ENGINE, src_pir, 'trace', 'faults=' + fp, 'seed=%d' % seed], stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, universal_newlines=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    return r.stdout


def trace_to_shot(txt, outer_data):
    """Shot dict in the direct-mode format from a trace (abort=0)."""
    det, fin, st, lam = [], [], None, None
    fq = None
    psi = None
    for line in txt.split('\n'):
        s = line.split()
        if not s:
            continue
        if s[0] == 'DET' and s[3] != 'value=0':
            det.append(int(s[1]))
        elif s[0] == 'REC' and s[-1] == 'kind=FINAL':
            fin.append(s[3].split('=')[1])
        elif s[0] == 'STATUS':
            st = s[1]
            lam = int(s[3].split('=')[1])
        elif s[0] == 'FRAMEQ':
            fq = (s[1][2:], s[2][2:])
        elif s[0] == 'PSI_OUT':
            psi = [float(x) for x in s[1:5]]
    d = dict(st=st, det=sorted(det))
    d['fx'] = ''.join(fq[0][q] for q in outer_data)
    d['fz'] = ''.join(fq[1][q] for q in outer_data)
    if psi is not None:
        d['fin'] = ''.join(fin)
        d['lam'] = lam
        d['psi'] = psi
    return d


class Dec:
    """t60t.py decoding for shots of one circuit (original PIR, production prior q)."""

    def __init__(self, pir, q, fit_chunk_gz, f1_cache):
        if PROTO not in sys.path:
            sys.path.insert(0, PROTO)
        os.chdir(PROTO)
        from post.soft import SoftAnalyzer
        from post.liftgap import LiftGap2
        from post.liftgap_t import TransientExtras
        self.A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q,
                              rej_mode='mark')
        self.mX, self.mZ = self.A.m['X'], self.A.m['Z']
        self.lgX = self.mX.ilp
        self.lgZ = LiftGap2(self.mZ, drop_dets=self.mZ.flag_cols)
        self.TE = TransientExtras(pir, self.lgZ, self.mZ, q, kappa=0.2, scale=1.0)
        if os.path.exists(f1_cache):
            c = json.load(open(f1_cache))
            self.TE.f1 = {(tuple([k[0][0], tuple(k[0][1])]), k[1]): v for k, v in c['f1']}
            self.TE.n_fit = c['n_fit']
        else:
            tmp = f1_cache + '.tmp.jsonl'
            with gzip.open(fit_chunk_gz, 'rt') as fi, open(tmp, 'w') as fo:
                for line in fi:
                    fo.write(line)
            sh = self.A.load(tmp)
            self.TE.fit(sh['D'][np.flatnonzero(sh['ok'])])
            os.remove(tmp)
            json.dump(dict(chunk=fit_chunk_gz, n_fit=self.TE.n_fit,
                           f1=[[[list(k[0]), k[1]], v] for k, v in self.TE.f1.items()]), open(f1_cache, 'w'))

    def decode(self, shots_path):
        """Returns dict with per-row arrays over ALL rows of the file: ok (tl2s), gX, gZ, g, F (1 for rejected)."""
        from post.liftgap_t import decode_with_extras, rows_for
        from post.decoders import fidelity
        rows = [json.loads(l) for l in open(shots_path)]
        keep = [i for i, d in enumerate(rows) if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        sh = self.A.load(shots_path)
        ok = sh['ok']
        idx = np.flatnonzero(ok)
        dec = self.A.decode(sh, only=ok)
        Dok = sh['D'][idx]
        sX = self.mX.syndromes(Dok)
        sZ = self.mZ.syndromes(Dok)
        self.lgX.soft_decode(sX)
        self.lgZ.soft_decode(sZ)
        pZ0, gZ0 = self.lgZ.decode(sZ)
        exs = [self.TE.extras(Dok[i]) for i in range(len(idx))]
        Xz = rows_for(self.lgZ, sZ)
        pZ, gZ, pwZ = decode_with_extras(self.lgZ, Xz, exs)
        a = dec['a'][idx]
        bz = dec['b'][idx] ^ pZ0 ^ pZ
        F = fidelity(sh['psi'][idx], a, bz) if len(idx) else np.zeros(0)
        gX = dec['gX'][idx]
        n = len(rows)
        out = dict(ok=np.zeros(n, bool), gX=np.zeros(n), gZ=np.zeros(n), F=np.ones(n), st=[d.get('st') for d in rows],
                   s=np.array([d['s'] for d in rows]))
        rid = np.array(keep, dtype=np.int64)[idx]
        out['ok'][rid] = True
        out['gX'][rid] = gX
        out['gZ'][rid] = gZ
        out['F'][rid] = F
        out['g'] = np.minimum(out['gX'], out['gZ'])
        out['rows'] = rows
        return out
