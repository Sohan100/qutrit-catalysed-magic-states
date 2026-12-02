"""Extended catalyst-transient extras for the outer Z sector (agent R7H_transients).

The production TransientExtras (post/liftgap_t.py) enumerates transients that every check series sees at most once.
A transient on a boundary qutrit with a single check of the detecting type that lives across both check points inside
one gate is seen twice by that series; with one detection masked (readout or ancilla fault, probability m = f1/2) the
other is a single deviation, which the TL2 rule tolerates.  Its three segments reveal the full Zbar parity, so the
output dephases (F = 1/2) whatever the outer syndrome.  This class adds those configurations:

  * table(allow_repeat=True) of transient2.py keeps configurations with a repeated series;
  * for a shot with deviation pattern C, a configuration ct with ct & C nonempty and ct - C = M (|M| <= 1) gets the
    production weight, except that a masked element of a series that ct sees twice uses m(c) = f1(c)/2 (the
    production kappa for 'related' elements is meant for distinct series);
  * pure=False drops the outcomes with no outer signature (the full Zbar), leaving only the ones the outer syndrome
    can confirm (variant without the est raise of every single-deviation shot).
"""
import math
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from post.liftgap_t import TransientExtras  # noqa: E402
from transient2 import Transients  # noqa: E402


class TransientExtrasH(TransientExtras):
    def __init__(self, pir_path, lg, mirror, lam_soft, kappa=0.2, scale=1.0, pure=True, rep_only=False, rep_scale=1.0):
        super().__init__(pir_path, lg, mirror, lam_soft, kappa=kappa, scale=scale)
        import hashlib, pickle
        h = hashlib.md5(open(pir_path, 'rb').read()).hexdigest()[:16]
        cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tabcache', 'T1_%s.pkl' % h)
        T1 = None
        if os.path.exists(cache):
            try:
                T1 = pickle.load(open(cache, 'rb'))
            except Exception:
                T1 = None
        if T1 is None:
            tr = Transients(pir_path)
            T1 = tr.table(allow_repeat=True)
            try:
                os.makedirs(os.path.dirname(cache), exist_ok=True)
                tmp = cache + '.%d' % os.getpid()
                pickle.dump(T1, open(tmp, 'wb')); os.replace(tmp, cache)
            except Exception:
                pass
        self.rep = {}
        for pat in T1:
            keys = [c[0] for c in pat]
            self.rep[pat] = len(set(keys)) != len(keys)
        if rep_only:
            T1 = {k: v for k, v in T1.items() if self.rep[k] or k in self.T}
        self.T = T1
        self.by_elem = defaultdict(list)
        for pat in self.T:
            for e in pat:
                self.by_elem[e].append(pat)
        self.pure = pure
        self.rep_scale = rep_scale       # weight factor of the configurations that one series sees twice

    def extras(self, D_row, pat=None):
        if pat is None:
            pat = self.pattern(D_row)
        if not pat:
            return []
        cands = set()
        for e in pat:
            cands.update(self.by_elem.get(e, ()))
        acc = defaultdict(float)
        post_tot = 0.0
        items = []
        for ct in cands:
            miss = ct - pat
            if len(miss) > 1:
                continue
            vis = ct & pat
            # the visible part must itself pass TL2 (one slot per series)
            vkeys = [c[0] for c in vis]
            if len(set(vkeys)) != len(vkeys):
                continue
            post = 1.0
            for c in vis:
                post /= self.f1.get(c, 0.5 / self.n_fit)
            for c in miss:
                if self.rep[ct] and any(x[0] == c[0] for x in vis):
                    post *= 0.5 * self.f1.get(c, 0.5 / self.n_fit)       # masked repeat of a visible series
                else:
                    post *= self.kappa if self._related(c, ct) else self.f1.get(c, 0.5 / self.n_fit)
            for c in pat - ct:
                if self._related(c, ct):
                    post *= self.kappa / self.f1.get(c, 0.5 / self.n_fit)
            if self.rep[ct]:
                post *= self.rep_scale
            for segs, p in self.T[ct].items():
                q = p * post * self.scale
                if q > 0:
                    items.append((segs, q))
                    post_tot += q
        if not items:
            return []
        norm = 0.95 / post_tot if post_tot > 0.95 else 1.0
        for segs, q in items:
            for nodes, t, w in self._outcome_sigs(segs):
                if not nodes and t == 0:
                    continue
                if not nodes and not self.pure:
                    continue
                acc[(nodes, t)] += q * norm * w
        out = []
        for (nodes, t), p in acc.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            out.append((np.array(sorted(nodes), dtype=np.int64), t, math.log((1 - p) / p), p / (1 - p)))
        return out
