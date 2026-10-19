"""Post-processing of protosim engine runs (spec Sec. 6), agent G1.

    python3 post/analyze.py <file.pir> <shots.jsonl> [--agg agg.json] [--boot 200] [--json out.json]

Per policy:
  strict   accept iff no detector fired anywhere (outer, catalyst, flags, ideal final round), the final catalyst
           string has zero syndrome and lambda = 1 (raw string).  Output logical exponents a = zbar . x_res,
           b = xbar . z_res (the engine's own F uses the same rule).
  correct  outer code decoded in both sectors (post/decoders.OuterDecoder: pymatching on the surface-code mirrors,
           BP+OSD for the BB code, majority votes for the Shor code), final catalyst string decoded with the
           catalyst's lookup table; accept iff lambda = 1.  No post-selection on detectors.
Reported: shots, acceptance, mean infidelity sum(1-F)/N_acc with a bootstrap standard error, the logical-error
split (a, b), unsupported/offline-fail counts.

Costs (spec Sec. 6, restart semantics), from <stem>.meta.json (compiled live counts and detector ticks) and the
protocol phases: stages OP (outer preparation), CP (catalyst preparation) and PASS (everything after both
preparations).  Strict policy with early termination at the first firing detector of the stage:
  E[qudit-ticks per accepted] = (E[C_OP]/A_OP + E[C_CP]/A_CP + E[C_PASS]) / A_PASS
with A_X the stage acceptance (A_PASS conditioned on both preparations), E[C_X] the mean cost of one attempt.
The joint acceptance A_OP*A_CP*A_PASS and the factored values are both reported.  Offline factory attempts are
charged as (attempts per shot) x (mean block size x block ticks).  Correct policy: full cost / acceptance.

Stratified runs (engine mode strat, k faults per shot): ``stratified(per_k, rate_hist, p_sim, p)`` combines
P_fail(p) = sum_k P(k;p) f_k and A(p) = sum_k P(k;p) a_k, with P(k;p) the Poisson-binomial law of the location
rates scaled from p_sim to p.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.decoders import fidelity, CatalystFinal, OuterDecoder  # noqa: E402


def _stem(p):
    return p[:-4] if p.endswith('.pir') else p


# ---------------------------------------------------------------------------------------------------------------
def load_shots(path):
    """Engine per-shot JSON lines -> dict of arrays."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('{"s"'):
                rows.append(json.loads(line))
    S = len(rows)
    out = dict(n=S, rows=rows)
    out['st'] = np.array([r['st'] for r in rows])
    out['nf'] = np.array([r.get('nf', 0) for r in rows])
    out['at'] = np.array([r.get('at', -1) for r in rows])
    out['det'] = [r.get('det', []) for r in rows]
    if S and 'fx' in rows[0]:
        out['fx'] = np.array([[int(ch) for ch in r['fx']] for r in rows], dtype=np.uint8)
        out['fz'] = np.array([[int(ch) for ch in r['fz']] for r in rows], dtype=np.uint8)
    has_fin = np.array(['fin' in r for r in rows], dtype=bool)
    out['has_fin'] = has_fin
    n2 = len(next((r['fin'] for r in rows if 'fin' in r), ''))
    out['fin'] = [r.get('fin', '0' * n2) for r in rows]
    out['lam'] = np.array([r.get('lam', -1) for r in rows])
    out['fs0'] = np.array([r.get('fs0', 0) for r in rows])
    out['psi'] = np.array([[complex(*r['psi'][0:2]), complex(*r['psi'][2:4])] if 'psi' in r else [0, 0]
                           for r in rows], dtype=complex)
    out['F'] = np.array([r.get('F', np.nan) for r in rows], dtype=float)
    return out


def det_matrix(dets, ndet):
    M = np.zeros((len(dets), ndet), dtype=np.uint8)
    for i, d in enumerate(dets):
        if d:
            M[i, d] = 1
    return M


def bootstrap_ratio(num, acc, nboot=200, seed=1):
    """mean of num over accepted shots, with a bootstrap standard error (resampling shots)."""
    num = np.asarray(num, dtype=float)
    acc = np.asarray(acc, dtype=bool)
    na = acc.sum()
    est = num[acc].sum() / na if na else float('nan')
    if na == 0 or nboot <= 0:
        return est, float('nan')
    rng = np.random.default_rng(seed)
    S = len(num)
    vals = []
    w = num * acc
    for _ in range(nboot):
        idx = rng.integers(0, S, S)
        a = acc[idx].sum()
        if a:
            vals.append(w[idx].sum() / a)
    return est, float(np.std(vals, ddof=1)) if len(vals) > 1 else float('nan')


# ---------------------------------------------------------------------------------------------------------------
class Protocol:
    """Everything post-processing needs about one written protocol."""

    def __init__(self, pir_path):
        self.pir = pir_path
        stem = _stem(pir_path)
        self.wmeta = json.load(open(stem + '.meta.json'))
        self.proto = self.wmeta.get('meta', {}).get('protocol', {})
        self.cat_info = self.wmeta.get('meta', {}).get('catalyst')
        self.outer = json.load(open(stem + '.outer.json'))
        self.ndet = self.wmeta['ndet']
        self.det_tick = np.array(self.wmeta['det_tick'])
        self.det_tags = self.wmeta['det_tags']
        self.tick_orig = np.array(self.wmeta['tick_orig'])
        self.live = np.array(self.wmeta['live_counts'], dtype=float)      # (ntick, 2)
        self.ntick = len(self.tick_orig)
        self.stage_of_det = np.array([self._stage(t) for t in self.det_tags])
        self._dec = None
        self._cat = None
        self.blocks = self._offline_blocks()

    @staticmethod
    def _stage(tags):
        for s in ('OPREP', 'CPREP'):
            if s in tags:
                return s
        return 'PASS'

    def _offline_blocks(self):
        """(local ticks, qudits) per offline block of the PIR (factory cost per attempt)."""
        out = []
        cur = None
        with open(self.pir) as f:
            for line in f:
                s = line.split('#', 1)[0].strip()
                if not s:
                    continue
                tok = s.split()
                if tok[0] == 'OFFLINE_BEGIN':
                    cur = dict(ticks=0, qudits=set())
                elif tok[0] == 'OFFLINE_END':
                    out.append(dict(ticks=cur['ticks'], qudits=len(cur['qudits'])))
                    cur = None
                elif cur is not None:
                    if tok[0] == 'TICK':
                        cur['ticks'] += 1
                    elif tok[0][0] == 'T' and tok[0] not in ('TICK', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR'):
                        cur['qudits'].update(int(x) for x in tok[1:])
        return out

    def first_compiled(self, t_orig):
        idx = np.flatnonzero(self.tick_orig >= t_orig)
        return int(idx[0]) if len(idx) else self.ntick

    def phase(self, name):
        for ph in self.proto.get('phases', []):
            if ph['name'] == name:
                return ph
        return None

    @property
    def decoder(self):
        if self._dec is None:
            self._dec = OuterDecoder(self.pir)
        return self._dec

    @property
    def catfinal(self):
        if self._cat is None:
            self._cat = CatalystFinal(self.cat_info)
        return self._cat

    # ------------------------------------------------------------------ resources
    def resources(self):
        live = self.live
        meta = self.proto
        fac_cost = np.mean([b['ticks'] * b['qudits'] for b in self.blocks]) if self.blocks else 0.0
        return dict(
            qubits_peak=int(live[:, 0].max()), qutrits_peak=int(live[:, 1].max()),
            qubits_alloc=int(self.wmeta['nqubits']), qutrits_alloc=int(self.wmeta['nqutrits']),
            ticks=int(self.ntick), ticks_orig=int(meta.get('ticks_orig', 0)),
            qubit_ticks=float(live[:, 0].sum()), qutrit_ticks=float(live[:, 1].sum()),
            offline_blocks=len(self.blocks), factory_cost_per_attempt=float(fac_cost),
            factory_qutrits=int(max((b['qudits'] for b in self.blocks), default=0)),
            catalyst=meta.get('catalyst', {}).get('resources'))

    def stage_windows(self):
        """compiled tick windows: OP [0, op_end), CP [cp0, cp1), PASS qubits from op_end, qutrits from cp1."""
        ph = {p['name']: p for p in self.proto.get('phases', [])}
        if 'outer_prep' in ph:
            op_end = ph['outer_prep']['t1']
        else:
            op_end = ph['outer_prep_rounds']['t1']
        cp0, cp1 = ph['catalyst_prep']['t0'], ph['catalyst_prep']['t1']
        return self.first_compiled(op_end), self.first_compiled(cp0), self.first_compiled(cp1)


# ---------------------------------------------------------------------------------------------------------------
def analyze(pir_path, shots_path, agg=None, nboot=200, policies=('strict', 'correct'), max_correct=None):
    P = Protocol(pir_path)
    sh = load_shots(shots_path)
    S = sh['n']
    res = dict(pir=pir_path, shots_file=shots_path, shots=S, resources=P.resources(),
               status={k: int((sh['st'] == k).sum()) for k in np.unique(sh['st'])})
    valid = ~np.isin(sh['st'], ['unsupported'])
    D = det_matrix(sh['det'], P.ndet)
    any_fired = D.any(axis=1)
    # ---------------- strict
    if 'strict' in policies:
        a0 = sh['fx'][:, [P.outer['data_ids'].index(q) for q in P.outer['zbar']]].sum(axis=1) % 2
        b0 = sh['fz'][:, [P.outer['data_ids'].index(q) for q in P.outer['xbar']]].sum(axis=1) % 2
        F = fidelity(sh['psi'], a0, b0)
        acc = valid & sh['has_fin'] & ~any_fired & (sh['fs0'] == 1) & (sh['lam'] == 1) & \
            ~np.isin(sh['st'], ['aborted', 'offline_fail'])
        infid, err = bootstrap_ratio(1 - F, acc, nboot)
        res['strict'] = dict(accepted=int(acc.sum()), acceptance=float(acc.mean()) if S else float('nan'),
                             infidelity=infid, infidelity_err=err,
                             logical_errors=dict(a=int((a0[acc] == 1).sum()), b=int((b0[acc] == 1).sum())),
                             engine_F_agrees=bool(np.allclose(F[acc & ~np.isnan(sh['F'])],
                                                              sh['F'][acc & ~np.isnan(sh['F'])], atol=1e-9)))
        res['strict'].update(strict_costs(P, sh, D, acc))
    # ---------------- correct
    if 'correct' in policies:
        idx = np.arange(S) if max_correct is None else np.arange(min(S, max_correct))
        ok = valid[idx] & sh['has_fin'][idx] & ~np.isin(sh['st'][idx], ['aborted', 'offline_fail'])
        a, b = P.decoder.decode(D[idx], sh['fx'][idx], sh['fz'][idx])
        fin = [sh['fin'][i] for i in idx]
        lam, syn0 = P.catfinal.decode(fin, correct=True)
        acc = ok & (lam == 1)
        F = fidelity(sh['psi'][idx], a, b)
        infid, err = bootstrap_ratio(1 - F, acc, nboot)
        res['correct'] = dict(shots=int(len(idx)), accepted=int(acc.sum()), acceptance=float(acc.mean()),
                              infidelity=infid, infidelity_err=err,
                              logical_errors=dict(a=int((a[acc] == 1).sum()), b=int((b[acc] == 1).sum())))
        live = P.live
        full = float(live.sum())
        fac = factory_cost_per_shot(P, agg, S)
        res['correct']['qudit_ticks_per_attempt'] = full + fac
        res['correct']['qudit_ticks_per_accepted'] = (full + fac) / acc.mean() if acc.any() else float('inf')
        res['correct']['factory_qudit_ticks_per_shot'] = fac
    return res


def factory_cost_per_shot(P, agg, S):
    if not agg or not P.blocks:
        return 0.0
    att = agg.get('offline_attempts', 0)
    return float(att) / max(S, 1) * P.resources()['factory_cost_per_attempt']


def strict_costs(P, sh, D, acc_strict):
    """Expected qudit-ticks per accepted state with early termination and stage restarts (strict policy)."""
    try:
        k_op, k_cp0, k_cp1 = P.stage_windows()
    except Exception as e:      # pragma: no cover
        return dict(cost_error=str(e))
    live = P.live
    T = P.ntick
    cq = np.concatenate([[0.0], np.cumsum(live[:, 0])])      # cq[k] = qubit-ticks in ticks < k
    ct = np.concatenate([[0.0], np.cumsum(live[:, 1])])
    S = D.shape[0]
    first = {}
    for st in ('OPREP', 'CPREP', 'PASS'):
        cols = np.flatnonzero(P.stage_of_det == st)
        if len(cols) == 0:
            first[st] = np.full(S, T, dtype=int)
            continue
        sub = D[:, cols].astype(bool)
        ticks = P.det_tick[cols]
        f = np.where(sub, ticks[None, :], T + 1).min(axis=1)
        first[st] = np.minimum(f, T)
    # the final check failure counts as a PASS failure at the final tick
    ok_op = first['OPREP'] >= T
    ok_cp = first['CPREP'] >= T
    C_op = cq[np.minimum(first['OPREP'] + 1, k_op)]                 # qubit ticks of the outer preparation
    C_cp = ct[np.minimum(first['CPREP'] + 1, k_cp1)] - ct[k_cp0]    # qutrit ticks of the catalyst preparation
    end_pass = np.minimum(first['PASS'] + 1, T)
    C_pass = (cq[np.maximum(end_pass, k_op)] - cq[k_op]) + (ct[np.maximum(end_pass, k_cp1)] - ct[k_cp1])
    A_op = ok_op.mean()
    A_cp = ok_cp.mean()
    both = ok_op & ok_cp
    A_pass = (acc_strict & both).sum() / max(both.sum(), 1)
    E_op, E_cp = C_op.mean(), C_cp.mean()
    E_pass = C_pass[both].mean() if both.any() else float('nan')
    if min(A_op, A_cp, A_pass) <= 0:
        cost = float('inf')
    else:
        cost = (E_op / A_op + E_cp / A_cp + E_pass) / A_pass
    return dict(A_op=float(A_op), A_cp=float(A_cp), A_pass=float(A_pass),
                joint_acceptance=float(acc_strict.mean()), factored_acceptance=float(A_op * A_cp * A_pass),
                E_cost_op=float(E_op), E_cost_cp=float(E_cp), E_cost_pass=float(E_pass),
                qudit_ticks_per_accepted=float(cost),
                note='factory (offline) attempts not included in the strict early-termination cost')


# ---------------------------------------------------------------------------------------------------------------
def poisson_binomial(rates_counts, kmax):
    """P(k) for k = 0..kmax of independent locations: rates_counts = [(rate, count), ...]."""
    P = np.zeros(kmax + 1)
    P[0] = 1.0
    for r, cnt in rates_counts:
        # binomial(cnt, r) truncated, via log-space pmf
        from scipy.stats import binom
        b = binom.pmf(np.arange(kmax + 1), int(cnt), float(r))
        P = np.convolve(P, b)[:kmax + 1]
    return P


def stratified(per_k, rate_hist, p_sim, p):
    """per_k: {k: dict(f=mean (1-F)*1_acc, a=acceptance, n=shots)}; rate_hist [[rate, count], ...] at p_sim."""
    rc = [(r * p / p_sim, c) for r, c in rate_hist]
    kmax = max(per_k)
    Pk = poisson_binomial(rc, kmax)
    P0 = Pk[0]
    Pfail = sum(Pk[k] * per_k[k]['f'] for k in per_k)
    A = sum(Pk[k] * per_k[k]['a'] for k in per_k)
    tail = 1.0 - Pk.sum()
    return dict(P_fail=float(Pfail), A=float(A), conditional_infidelity=float(Pfail / A) if A > 0 else float('nan'),
                P_k=Pk.tolist(), tail_mass_beyond_kmax=float(tail))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pir')
    ap.add_argument('shots')
    ap.add_argument('--agg', default=None)
    ap.add_argument('--boot', type=int, default=200)
    ap.add_argument('--json', default=None)
    ap.add_argument('--policies', default='strict,correct')
    a = ap.parse_args(argv)
    agg = json.load(open(a.agg)) if a.agg else None
    if agg and 'agg' in agg:
        agg = agg['agg']
    res = analyze(a.pir, a.shots, agg=agg, nboot=a.boot, policies=tuple(a.policies.split(',')))
    s = json.dumps(res, indent=1, default=float)
    if a.json:
        open(a.json, 'w').write(s)
    print(s)


if __name__ == '__main__':
    main()
