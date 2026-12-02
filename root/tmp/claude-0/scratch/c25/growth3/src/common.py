"""Shared helpers for the set-3 growth simulation (agent G3, campaign c25).

Paths, designs, chunk discovery, record loading and the outer-code bookkeeping (FINAL detectors, last noisy record
of every outer check, data ordering) that the growth needs.  Nothing here modifies @QCAT_ROOT@/root/home/claude/work/protosim.
"""
import glob
import gzip
import json
import os
import re
import shutil
import sys

import numpy as np

PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
SCR = '@QCAT_ROOT@/root/tmp/claude-0/scratch'
G3 = SCR + '/c25/growth3'
TMP = G3 + '/tmp'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)

# design -> (noise, production decoder kind, escape start used by v9)
DESIGNS = {
    'dev17l': ('SI1000', 't60t', '7x7'),
    'dev18j': ('SI1000', 't60t', '9x7'),
    'dev22q': ('SD6', 't60t', '7x7'),
    'dev22j': ('SD6', 't60t', '9x7'),
    's3a': ('SI1000', 't60b', '9x7'),
    's3as': ('SD6', 't60b', '9x7'),
}
PROD_DIRS = [SCR + '/c17/prod', SCR + '/c23/prod', SCR + '/c25/prod']
POINTS = ('0.0005', '0.001', '0.002')


def pir_path(name, noise, p):
    return '%s/runs/pir/%s_%s_%s.pir' % (PROTOSIM, name, noise, p)


def chunks(name, noise, p, dirs=None):
    """[(tag path without extension, n_total, decoded npz path or None, q string or None)] of every chunk with
    engine totals and records."""
    out = []
    for d in dirs or PROD_DIRS:
        for ej in sorted(glob.glob('%s/%s.%s.%s.s*.engine.json' % (d, name, noise, p))):
            tag = ej[:-len('.engine.json')]
            if not (os.path.exists(tag + '.jsonl.gz') or os.path.exists(tag + '.jsonl')):
                continue
            try:
                nt = int(json.load(open(ej))['agg']['shots'])
            except Exception:
                continue
            npz = sorted(glob.glob(tag + '.jsonl.q*.npz'))
            q = None
            if npz:
                q = re.search(r'\.jsonl\.q([0-9.e+-]+)\.npz$', npz[0]).group(1)
            out.append((tag, nt, npz[0] if npz else None, q))
    return out


def seed_of(tag):
    return int(re.search(r'\.s(\d+)$', tag).group(1))


def plain_jsonl(tag):
    """Path of an uncompressed copy of the chunk records (the production loaders read plain files).  Returns
    (path, is_temporary)."""
    if os.path.exists(tag + '.jsonl') and not os.path.exists(tag + '.jsonl.gz'):
        return tag + '.jsonl', False
    os.makedirs(TMP, exist_ok=True)
    dst = os.path.join(TMP, os.path.basename(tag) + '.%d.jsonl' % os.getpid())
    with gzip.open(tag + '.jsonl.gz', 'rb') as fi, open(dst, 'wb') as fo:
        shutil.copyfileobj(fi, fo, 1 << 20)
    return dst, True


class OuterInfo:
    """Outer code of a pass PIR: data order of fx/fz, check matrices, FINAL detectors and the record they compare
    with (the last noisy record of each check)."""

    def __init__(self, pir):
        stem = pir[:-4]
        self.pir = pir
        self.outer = json.load(open(stem + '.outer.json'))
        self.meta = json.load(open(stem + '.meta.json'))
        o = self.outer
        self.R = int(o['geometry']['rows'])
        self.C = int(o['geometry']['cols'])
        self.col = int(o['geometry']['col'])
        self.xrow = int(o['geometry']['xrow'])
        self.data_ids = list(o['data_ids'])
        self.n = len(self.data_ids)
        self.HX = np.array(o['HX'], dtype=np.uint8)
        self.HZ = np.array(o['HZ'], dtype=np.uint8)
        self.zbar_pos = [self.data_ids.index(q) for q in o['zbar']]
        self.xbar_pos = [self.data_ids.index(q) for q in o['xbar']]
        # FINAL detectors from the chains: key 'Z|a' / 'X|a' -> list of [det, stage, mode]
        chains = self.meta['meta']['protocol']['chains']
        self.chains = chains
        from core.ir import read_pir
        d = read_pir(pir)
        self.instrs = d['instrs']
        dets = {ins['id']: ins for ins in d['instrs'] if ins['op'] == 'DET'}
        self.final = {}          # ('Z'|'X', a) -> (det id, ideal rec, last rec or None)
        for key, ch in chains.items():
            typ, a = key.split('|')[0], key.split('|')[1:]
            if typ not in ('Z', 'X') or len(a) != 1:
                continue
            a = int(a[0])
            fin = [e for e in ch if e[1] == 'FINAL']
            assert len(fin) == 1, (key, fin)
            did = fin[0][0]
            ins = dets[did]
            assert 'FINAL' in ins['tags'] and ins['kind'] == 'Q'
            recs = sorted(r for c_, r in ins['terms'])
            if fin[0][2] == 'diff':
                assert len(recs) == 2
                self.final[(typ, a)] = (did, recs[1], recs[0])
            else:
                assert fin[0][2] == 'abs' and len(recs) == 1
                self.final[(typ, a)] = (did, recs[0], None)
        assert len([k for k in self.final if k[0] == 'Z']) == self.HZ.shape[0]
        assert len([k for k in self.final if k[0] == 'X']) == self.HX.shape[0]
        self.fz_det = np.array([self.final[('Z', a)][0] for a in range(self.HZ.shape[0])])
        self.fx_det = np.array([self.final[('X', a)][0] for a in range(self.HX.shape[0])])
        # plaquette geometry of the checks (rows of HX / HZ in surface_layout order)
        from gadgets import outer as O
        _, plaqs = O.surface_layout(self.R, self.C)
        self.zplaq = [p for p in plaqs if p['type'] == 'Z']
        self.xplaq = [p for p in plaqs if p['type'] == 'X']
        for a, p in enumerate(self.zplaq):
            assert sorted(np.flatnonzero(self.HZ[a]).tolist()) == sorted(r * self.C + c for r, c in p['supp'])
        for a, p in enumerate(self.xplaq):
            assert sorted(np.flatnonzero(self.HX[a]).tolist()) == sorted(r * self.C + c for r, c in p['supp'])
        # data index q <-> (r, c): surface_layout puts (r, c) at r*C + c and data_ids[q] is its qubit
        self.rc_of = [(q // self.C, q % self.C) for q in range(self.n)]

    def m_last(self, D, fx, fz):
        """Last noisy record of every outer check (engine convention: deviation from the ideal value 0):
        m_last = D_final xor synd(fx, fz).  Returns (mZ (S, nZ), mX (S, nX)) uint8."""
        sZ = (fx.astype(np.int64) @ self.HZ.T.astype(np.int64)) % 2
        sX = (fz.astype(np.int64) @ self.HX.T.astype(np.int64)) % 2
        mZ = (D[:, self.fz_det].astype(np.int64) ^ sZ).astype(np.uint8)
        mX = (D[:, self.fx_det].astype(np.int64) ^ sX).astype(np.uint8)
        return mZ, mX
