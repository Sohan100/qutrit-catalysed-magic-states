"""Soft policy (main session): strict post-selection on catalyst and flag detectors, correction plus complementary-gap
post-selection on the outer code.

Engine runs for this policy use circuits built with outer_ps=False and abort=1, so a shot is aborted at the first
firing catalyst or flag detector and the outer detectors are only recorded.  A non-aborted shot is accepted iff its
final catalyst string has zero syndrome and lambda = 1 and the smaller of the two outer gaps is at least the cut.

    from post.soft import SoftAnalyzer
    A = SoftAnalyzer(pir_path)
    r = A.analyze(shots_jsonl, n_total)          # n_total: all shots including aborted ones
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.decoders import fidelity  # noqa: E402
from post.mirror import build_mirror, make_gap_matching, decode_gap  # noqa: E402

CUTS = (0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120)


def pir_det_tags(path):
    tags = {}
    for line in open(path):
        if line.startswith('DET '):
            f = line.split()
            tags[int(f[1])] = set(f[2].split(','))
    return tags


class SoftAnalyzer:
    def __init__(self, pir_path, cat_z=0.0, policy='strictcat', window=False, rejw=None, xdec='match', nproc=1,
                 tref=None, lam_soft=0.0, rej_mode='drop'):
        # rejw (main session): mirror reject_windows ('layers': X on a column qubit inside its own fan-out/CC window
        # is forbidden); xdec: 'match' (matching with the boundary trick) or 'ilp' (exact min-weight gap by integer
        # programming, needed when the X-sector observable is time dependent, post/ilpdec.py)
        # window=False: the X-sector decoding problem includes the outer preparation (no qubit-side real-time
        # decoders in the soft designs, so the raw detectors are the natural ones)
        # policy 'strictcat': every catalyst PASS/FINAL detector and flag is post-selected (abort runs);
        # policy 'tl': time-like tolerant catalyst rule (post/softcat.py), flags ignored, final string decoded with
        # the catalyst lookup table (needs cat_abs=True, cat_ps='prep', flag_ps=False circuits)
        self.policy = policy
        self.nproc = nproc
        # cat_z=0: no catalyst-leak Z channel in the decoding model (shots with any catalyst detection are rejected)
        self.pir = pir_path
        stem = pir_path[:-4]
        self.outer = json.load(open(stem + '.outer.json'))
        self.tags = pir_det_tags(pir_path)
        self.ndet = max(self.tags) + 1 if self.tags else 0
        self.zbar_pos = [self.outer['data_ids'].index(q) for q in self.outer['zbar']]
        self.xbar_pos = [self.outer['data_ids'].index(q) for q in self.outer['xbar']]
        self.m = {}
        self.notes = {}
        self.qrule = None
        if policy in ('tl', 'tl2', 'tl2s'):
            from post.softcat import CatalystSeries
            from post.decoders import CatalystFinal
            self.cser = CatalystSeries(pir_path)
            wmeta = json.load(open(stem + '.meta.json'))
            self.catfinal = CatalystFinal(wmeta['meta']['catalyst'])
            # Steane-measured catalysts (QLINK_CATBLOCK, set 3a of v9) use the qudit-level rule of post/softcat_q.py,
            # as post/softbb.py does for set 2a; SOFT_CATRULE=tl2 forces the per-check rule
            if os.environ.get('SOFT_CATRULE', 'auto') != 'tl2':
                with open(pir_path) as fh:
                    steane = any(l.startswith('QLINK_CATBLOCK') for l in fh)
                if steane:
                    from post.softcat_q import QuditRule
                    self.qrule = QuditRule(pir_path)
        for s in 'XZ':
            m = build_mirror(pir_path, s, cat_z=cat_z, reject_windows=(rejw if s == 'X' else None), lam_det=True,
                             window=window, tref=tref, lam_soft=lam_soft, rej_mode=(rej_mode if s == 'X' else 'drop'))
            # flags that are not post-selected are not part of the decoding problem; post-selected flags (witness
            # qubits, main session) stay in it as detectors whose value is 0 in every accepted shot
            drop = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and 'FLAG' in self.tags[src[1]]
                    and 'PS' not in self.tags[src[1]]]
            m.flag_cols = drop
            nb = make_gap_matching(m, drop)
            m.ilp = None
            if s == 'X' and xdec == 'ilp':
                from post.ilpdec import ILPGap
                m.ilp = ILPGap(m, drop_dets=drop)
                nb = 0
            if s == 'X' and xdec == 'lift2':
                # main session: window markers and post-selected witness detectors as pair constraints
                from post.liftgap import LiftGap2
                # copy flags (CPF, main session 2026-10-05) are post-selected like the witnesses: pair constraints
                wit = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and
                       ('WIT' in self.tags[src[1]] or 'CPF' in self.tags[src[1]])]
                m.ilp = LiftGap2(m, drop_dets=drop, constraint_dets=wit)
                nb = 0
            if s == 'X' and xdec == 'lift':
                # exact gap on the 4-sheet lift (post/liftgap.py), same values as 'ilp'
                from post.liftgap import LiftGap
                m.ilp = LiftGap(m, drop_dets=drop)
                nb = 0
            if nb:
                print('warning: sector %s: %d bulk edges conflict with the boundary observable (dropped), p=%.3g'
                      % (s, nb, m.notes['gap_nonboundary_obs_components']['total_probability']))
            self.m[s] = m
            self.notes[s] = dict(m.notes)

    def load(self, path):
        rows = [json.loads(l) for l in open(path)]
        keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        S = len(keep)
        D = np.zeros((S, self.ndet), dtype=np.uint8)
        fx = np.zeros((S, len(self.outer['data_ids'])), dtype=np.uint8)
        fz = np.zeros_like(fx)
        psi = np.zeros((S, 2), dtype=complex)
        ok = np.zeros(S, dtype=bool)
        nf = np.zeros(S, dtype=int)
        for i, d in enumerate(keep):
            for j in d.get('det', []):
                D[i, j] = 1
            fx[i] = [int(ch) for ch in d['fx']] if isinstance(d['fx'], str) else d['fx']
            fz[i] = [int(ch) for ch in d['fz']] if isinstance(d['fz'], str) else d['fz']
            p = d['psi']
            psi[i] = [p[0] + 1j * p[1], p[2] + 1j * p[3]]
            ok[i] = d.get('fs0') == 1 and d.get('lam') == 1
            nf[i] = d.get('nf', -1)
        # no post-selected detector may have fired
        ps = np.array([('PS' in self.tags[j]) for j in range(self.ndet)], dtype=bool)
        if S:
            ok &= ~(D[:, ps].any(axis=1))
        lam_out, catok_out = None, None
        if self.policy in ('tl', 'tl2', 'tl2s') and S and self.qrule is not None:
            # qudit rule: per-qudit tolerance in the Steane rounds, final string corrected on a flagged qutrit before
            # lambda is read (post/softcat_q.py)
            fin = [d['fin'] for d in keep]
            catok, M = self.qrule.accept(D, fin)
            lam = self.qrule.lam(M)
            ok = (lam == 1) & catok & ~(D[:, ps].any(axis=1))
            lam_out, catok_out = lam, catok & ~(D[:, ps].any(axis=1))
        elif self.policy in ('tl', 'tl2', 'tl2s') and S:
            fin = [d['fin'] for d in keep]
            if self.policy == 'tl2s':
                # strict final check (main session): zero X-check syndrome of the final readout and raw lambda = 1,
                # so that catalyst errors at the very end can mask a wrong lambda only through a full Z_L
                lam, syn0 = self.catfinal.decode(fin, correct=False)
                ok = (lam == 1) & syn0 & self.cser.accept_matrix2(D) & ~(D[:, ps].any(axis=1))
            else:
                lam, syn0 = self.catfinal.decode(fin, correct=True)
                acc = self.cser.accept_matrix(D) if self.policy == 'tl' else self.cser.accept_matrix2(D)
                ok = (lam == 1) & acc & ~(D[:, ps].any(axis=1))
        out = dict(D=D, fx=fx, fz=fz, psi=psi, ok=ok, nf=nf, rows=len(rows))
        if lam_out is not None:
            out['lam'] = lam_out
            out['rest'] = catok_out
        return out

    def decode(self, sh, only=None):
        """only: optional bool mask of shots that need a decoding (the ILP decoder skips the others: gap 0)."""
        D = sh['D']
        out = {}
        for s in 'XZ':
            synd = self.m[s].syndromes(D)
            if self.m[s].flag_cols:
                synd[:, self.m[s].flag_cols] = 0      # flags are not part of the outer decoding problem
            if getattr(self.m[s], 'ilp', None) is not None:
                pred = np.zeros(synd.shape[0], dtype=np.uint8)
                gap = np.zeros(synd.shape[0])
                sel = np.arange(synd.shape[0]) if only is None else np.flatnonzero(only)
                if len(sel):
                    if hasattr(self.m[s].ilp, 'Dp'):
                        pp, gg = self.m[s].ilp.decode(synd[sel])
                    else:
                        pp, gg = self.m[s].ilp.decode(synd[sel], nproc=self.nproc)
                    pred[sel] = pp
                    gap[sel] = gg
            else:
                pred, gap = decode_gap(self.m[s], synd)
            out[s] = (pred, gap)
        a = (sh['fx'][:, self.zbar_pos].sum(axis=1) % 2) ^ out['X'][0]
        b = (sh['fz'][:, self.xbar_pos].sum(axis=1) % 2) ^ out['Z'][0]
        F = fidelity(sh['psi'], a, b) if len(a) else np.zeros(0)
        gmin = np.minimum(out['X'][1], out['Z'][1]) if len(a) else np.zeros(0)
        return dict(a=a, b=b, F=F, gX=out['X'][1], gZ=out['Z'][1], gmin=gmin)

    def analyze(self, shots_path, n_total, cuts=CUTS):
        sh = self.load(shots_path)
        dec = self.decode(sh, only=sh['ok'])
        ok = sh['ok']
        res = dict(n_total=int(n_total), n_nonaborted=int(len(ok)), n_ps_ok=int(ok.sum()), cuts=[])
        for g in cuts:
            acc = ok & (dec['gmin'] >= g)
            na = int(acc.sum())
            infid = float(np.sum(1 - dec['F'][acc]) / na) if na else float('nan')
            nerr = int(np.sum(dec['F'][acc] < 0.5))
            # calibrated-gap estimate of the outer logical error among accepted shots (per sector, summed)
            calib = float(np.sum(1 / (1 + 10 ** (dec['gX'][acc] / 10)) + 1 / (1 + 10 ** (dec['gZ'][acc] / 10))) / na) \
                if na else float('nan')
            res['cuts'].append(dict(cut=g, accepted=na, acceptance=na / n_total, infidelity=infid, n_err=nerr,
                                    calib_outer=calib))
        res['detail'] = dict(F=dec['F'][ok].tolist()[:0])
        self.last = dict(sh=sh, dec=dec)
        return res
