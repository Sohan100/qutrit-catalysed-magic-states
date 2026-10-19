"""protosim driver: build the engine, run its modes, read outputs, stratified estimates, fidelity helper.

    from core.run import Engine, read_shots, fidelity, stratified, poisson_binomial
    eng = Engine()                                  # builds engine/protosim if a source is newer
    agg = eng.direct('x.pir', shots=10**5, seed=1, abort=1, out='x.jsonl')
    shots = read_shots('x.jsonl')
    z = eng.zero('x.pir', shots=200)                # {'violations': 0, ...}

Per-shot record (direct/strat `out=` files, JSON lines): see core/README.md ("Engine output").
"""
import json
import math
import os
import subprocess

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ENGINE_DIR = os.path.join(ROOT, 'engine')
ENGINE = os.path.join(ENGINE_DIR, 'protosim')
BUILD = ['g++', '-O3', '-march=native', '-std=c++17', '-o', ENGINE, os.path.join(ENGINE_DIR, 'protosim.cpp')]

W = np.exp(2j * np.pi / 3)
# |omega^2> in the basis {|+>_L, |->_L} = {|Psi>, Zbar|Psi>}
OMEGA2 = np.array([(1 + W ** 2) / 2, (1 - W ** 2) / 2])


def build(force=False):
    srcs = [os.path.join(ENGINE_DIR, 'protosim.cpp')] + \
        [os.path.join(ENGINE_DIR, 'src', f) for f in os.listdir(os.path.join(ENGINE_DIR, 'src'))]
    if not force and os.path.exists(ENGINE):
        t = os.path.getmtime(ENGINE)
        if all(os.path.getmtime(s) <= t for s in srcs):
            return ENGINE
    subprocess.run(['nice', '-n', '10'] + BUILD, check=True)
    return ENGINE


class EngineError(RuntimeError):
    pass


class Engine:
    def __init__(self, path=None, nice=10, build_now=True):
        self.path = path or ENGINE
        self.nice = nice
        if build_now and path is None:
            build()

    def _run(self, pir, mode, **kw):
        cmd = ['nice', '-n', str(self.nice), self.path, pir, mode] + ['%s=%s' % (k, v) for k, v in kw.items() if v is not None]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode not in (0, 1):
            raise EngineError('%s\n%s' % (' '.join(cmd), r.stderr))
        return r

    def info(self, pir):
        return json.loads(self._run(pir, 'info').stdout)

    def zero(self, pir, shots=100, seed=1, out=None, **kw):
        r = self._run(pir, 'zero', shots=shots, seed=seed, out=out, **kw)
        return json.loads(r.stdout)

    def direct(self, pir, shots=1000, seed=1, abort=0, out=None, maxsec=None, outall=None, **kw):
        r = self._run(pir, 'direct', shots=shots, seed=seed, abort=abort, out=out, maxsec=maxsec, outall=outall, **kw)
        return json.loads(r.stdout)

    def strat(self, pir, k, shots=1000, seed=1, abort=0, out=None, maxsec=None, outall=None, **kw):
        r = self._run(pir, 'strat', k=k, shots=shots, seed=seed, abort=abort, out=out, maxsec=maxsec, outall=outall, **kw)
        return json.loads(r.stdout)

    def single(self, pir, samples=2, out=None, dump=0, **kw):
        r = self._run(pir, 'single', samples=samples, out=out, dump=dump, **kw)
        return json.loads(r.stdout)

    def trace(self, pir, faults=None, seed=1, **kw):
        """Run trace mode. `faults`: path, or a list of (line, target, *paulis) / ('@loc', *paulis) tuples."""
        fpath = None
        if faults is not None and not isinstance(faults, str):
            fpath = pir + '.faults.tmp'
            with open(fpath, 'w') as f:
                for ft in faults:
                    f.write(' '.join(str(x) for x in ft) + '\n')
            faults = fpath
        r = self._run(pir, 'trace', faults=faults, seed=seed, **kw)
        if fpath:
            os.remove(fpath)
        return parse_trace(r.stdout)


# ----------------------------------------------------------------------------------------------- outputs
def read_shots(path):
    """Read the per-shot JSON lines of direct/strat/zero runs. psi -> complex array of 2."""
    out = []
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            d = json.loads(line)
            if 'psi' in d:
                p = d['psi']
                d['psi'] = np.array([complex(p[0], p[1]), complex(p[2], p[3])])
            out.append(d)
    return out


def parse_trace(text):
    """Parse trace output into a dict of lists (see core/TRACE_FORMAT.md)."""
    res = dict(faults=[], recs={}, choices=[], offline=[], rtdec=[], dets={}, info=[], status=None,
               frameq=None, framet=None, psi_out=None)
    for line in text.splitlines():
        tok = line.split()
        if not tok:
            continue
        h = tok[0]
        kv = {}
        for t in tok[1:]:
            if '=' in t:
                k, v = t.split('=', 1)
                kv[k] = v
        if h == 'FAULT':
            res['faults'].append(kv)
        elif h == 'REC':
            res['recs'][int(tok[1])] = dict(value=int(kv['value']), ideal=int(kv['ideal']), flip=int(kv['flip']),
                                            kind=kv['kind'], tick=int(kv['tick']))
        elif h == 'CHOICE':
            kv['seq'] = int(tok[1])
            kv['P'] = float(kv['P'])
            res['choices'].append(kv)
        elif h == 'OFFLINE':
            res['offline'].append(kv)
        elif h == 'RTDEC':
            res['rtdec'].append(kv)
        elif h == 'DET':
            res['dets'][int(tok[1])] = int(kv['value'])
        elif h == 'INFO':
            res['info'].append(line[5:])
        elif h == 'STATUS':
            res['status'] = dict(status=tok[1], abort_tick=int(kv['abort_tick']), lam=int(kv['lambda']))
        elif h == 'FRAMEQ':
            res['frameq'] = (kv['x'], kv['z'])
        elif h == 'FRAMET':
            res['framet'] = (kv['x'], kv['z'])
        elif h == 'PSI_OUT':
            v = [float(x) for x in tok[1:5]]
            res['psi_out'] = np.array([complex(v[0], v[1]), complex(v[2], v[3])])
    return res


# ----------------------------------------------------------------------------------------------- fidelity
def apply_logical(psi, a, b):
    """Xbar^a Zbar^b psi in the basis {|Psi>, Zbar|Psi>} (= {|+>_L, |->_L}): Zbar swaps, Xbar = diag(1, -1)."""
    psi = np.array(psi, dtype=complex)
    if b % 2:
        psi = psi[::-1].copy()
    if a % 2:
        psi = psi * np.array([1, -1])
    return psi


def fidelity(psi, a=0, b=0):
    """F = |<omega^2| Xbar^a Zbar^b psi_out>|^2 (spec Sec. 6)."""
    out = apply_logical(psi, a, b)
    return float(abs(np.vdot(OMEGA2, out)) ** 2)


def logical_frame(fx, fz, data_ids, xbar, zbar):
    """Logical part (a, b) of a frame that commutes with the outer stabilizers: a = x . zbar, b = z . xbar.
    fx, fz: bit strings over data_ids (as in the per-shot output)."""
    pos = {q: i for i, q in enumerate(data_ids)}
    a = sum(int(fx[pos[q]]) for q in zbar) % 2
    b = sum(int(fz[pos[q]]) for q in xbar) % 2
    return a, b


# ----------------------------------------------------------------------------------------------- stratified
def poisson_binomial(rate_hist, kmax, scale=1.0):
    """P(k faults) for k = 0..kmax, exact, for independent locations with rates given as a histogram
    [[rate, count], ...] (the engine's `rate_hist`), each rate multiplied by `scale`.
    Uses the product of binomial generating functions, truncated at kmax."""
    poly = np.zeros(kmax + 1)
    poly[0] = 1.0
    logp0 = 0.0
    for r, n in rate_hist:
        r = float(r) * scale
        n = int(n)
        if r <= 0 or n == 0:
            continue
        if r >= 1:
            raise ValueError('rate >= 1')
        o = r / (1 - r)
        logp0 += n * math.log1p(-r)
        # coefficients C(n, m) o^m, m = 0..kmax
        g = np.zeros(kmax + 1)
        c = 1.0
        for m in range(0, min(n, kmax) + 1):
            if m > 0:
                c *= (n - m + 1) / m * o
            g[m] = c
        poly = np.convolve(poly, g)[:kmax + 1]
    return poly * math.exp(logp0)


def stratified(rate_hist, f_k, a_k, p_scale=1.0, kmax=None):
    """P_fail(p) = sum_k P(k;p) f_k, A(p) = sum_k P(k;p) a_k, conditional infidelity P_fail / A.
    f_k[k] = mean of (1-F) 1_acc among k-fault shots, a_k[k] = acceptance among k-fault shots (k = 0, 1, ...).
    Returns dict with P_fail, A, cond, and the truncation mass P(k > kmax)."""
    K = len(f_k) - 1 if kmax is None else kmax
    P = poisson_binomial(rate_hist, K, p_scale)
    Pf = float(np.dot(P[:len(f_k)], f_k[:K + 1]))
    A = float(np.dot(P[:len(a_k)], a_k[:K + 1]))
    return dict(P_fail=Pf, A=A, cond=Pf / A if A > 0 else float('nan'), P_k=P.tolist(), tail=float(max(0.0, 1 - P.sum())))


def strat_stats(shots):
    """f_k and a_k contributions from the shots of one strat run (all with the same k)."""
    n = len(shots)
    acc = [s for s in shots if s['st'] == 'accepted']
    a = len(acc) / n if n else float('nan')
    f = sum(1 - s.get('F', 1.0) for s in acc) / n if n else float('nan')
    return dict(n=n, a_k=a, f_k=f)


def bootstrap_infidelity(shots, nboot=200, seed=0):
    """Mean infidelity over strict-accepted shots with a bootstrap standard error."""
    e = np.array([1 - s['F'] for s in shots if s['st'] == 'accepted' and 'F' in s])
    if len(e) == 0:
        return float('nan'), float('nan'), 0
    rng = np.random.default_rng(seed)
    bs = [rng.choice(e, size=len(e), replace=True).mean() for _ in range(nboot)]
    return float(e.mean()), float(np.std(bs)), len(e)
