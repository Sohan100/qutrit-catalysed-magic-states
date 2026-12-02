"""Aggregate per-shot decoder outputs into results.csv, paired.csv and soft.csv.

  python analyze.py            writes results.csv, paired.csv, soft.csv, timing.csv in the decoders folder

results.csv  one row per (point, decoder) over every block that decoder finished: shots, block failures
             (any of the k observables wrong), logical-0 failures (observable 0 wrong), per-round rates with
             95% Wilson intervals, CPU time per shot, convergence.
paired.csv   one row per (point, decoder) against Relay-BP on the blocks both finished: failures of each,
             discordant counts and the two-sided exact binomial p-value on the discordant shots.
soft.csv     post-selection curves for the free scores (no extra decodes): keep the most confident fraction of
             shots and report block and logical-0 failures among the kept shots.
"""
import sys
sys.dont_write_bytecode = True
import csv
import glob
import json
import os
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import points  # noqa: E402

D = points.D
DECS = ['relay', 'relay1', 'relay_alt', 'relay_xyz', 'gari', 'gari8', 'tess', 'tess_full', 'beam64', 'beam8', 'bposd', 'bplsd']
REJECT = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3]


def wilson(f, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    ph = f / n
    den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def per_round(P, r):
    return 1 - (1 - P) ** (1.0 / r) if P < 1 else 1.0


def load(stem, dec, blocks=None):
    files = sorted(glob.glob(os.path.join(D, 'out', stem, dec, 'b*.npz')))
    out = {}
    for fp in files:
        b = int(os.path.basename(fp)[1:5])
        if blocks is not None and b not in blocks:
            continue
        try:
            out[b] = dict(np.load(fp, allow_pickle=False))
        except Exception:
            continue
    return out


def cat(res, key, blocks):
    return np.concatenate([res[b][key] for b in blocks]) if blocks else np.zeros(0)


def binom_p(b, c):
    from scipy.stats import binomtest
    if b + c == 0:
        return 1.0
    return float(binomtest(b, b + c, 0.5).pvalue)


def soft_curve(fail_b, fail0, score, rng):
    """score: higher = less confident.  Ties broken at random.  Returns rows per reject fraction."""
    n = len(score)
    order = np.lexsort((rng.random(n), -score))     # most suspicious first
    rows = []
    for rf in REJECT:
        nrej = int(round(rf * n))
        keep = np.ones(n, dtype=bool)
        keep[order[:nrej]] = False
        rows.append((rf, int(keep.sum()), int(fail_b[keep].sum()), int(fail0[keep].sum())))
    return rows


def main():
    stems = sorted(os.listdir(os.path.join(D, 'out')))
    res_rows, pair_rows, soft_rows, hyb_rows = [], [], [], []
    rng = np.random.default_rng(7)
    for stem in stems:
        q = points.parse_stem(stem)
        r = q['rounds']
        data = {d: load(stem, d) for d in DECS}
        data = {d: v for d, v in data.items() if v}
        for d, res in data.items():
            blocks = sorted(res)
            fb = cat(res, 'fail_block', blocks)
            f0 = cat(res, 'fail0', blocks)
            cpu = cat(res, 'cpu', blocks).astype(np.float64)
            act = cat(res, 'active', blocks)
            conv = cat(res, 'conv', blocks)
            n = len(fb)
            F, F0 = int(fb.sum()), int(f0.sum())
            P, P0 = F / n, F0 / n
            lo, hi = wilson(F, n)
            lo0, hi0 = wilson(F0, n)
            ca = cpu[act] if act.any() else np.zeros(1)
            hosts = sorted(set(str(res[b]['host']) for b in blocks))
            res_rows.append(dict(
                code=q['n'], noise=q['model'], p=q['p'], rounds=r, basis=q['basis'], decoder=d, shots=n,
                blocks=len(blocks), fail_block=F, P_L_block=P, LER_round=per_round(P, r),
                LER_round_lo=per_round(lo, r), LER_round_hi=per_round(hi, r), fail_obs0=F0, P_L_obs0=P0,
                LER0_round=per_round(P0, r), LER0_round_lo=per_round(lo0, r), LER0_round_hi=per_round(hi0, r),
                cpu_ms_per_shot=1e3 * cpu.mean(), cpu_ms_active_mean=1e3 * ca.mean(),
                cpu_ms_active_median=1e3 * np.median(ca), cpu_ms_p99=1e3 * np.percentile(ca, 99),
                cpu_ms_max=1e3 * ca.max(), core_hours_per_1e6=cpu.mean() * 1e6 / 3600,
                frac_active=float(act.mean()), frac_not_conv=float((~conv[act]).mean()) if act.any() else 0.0,
                hosts=';'.join(hosts)))
            # free-score soft curves
            w = cat(res, 'weight', blocks)
            it = cat(res, 'iters', blocks).astype(np.float64)
            scores = {}
            if np.isfinite(w).all() and d != 'tess':
                scores['weight'] = w
            scores['iters'] = it
            scores['notconv_iters'] = (~conv).astype(np.float64) * 1e6 + it
            for sname, sc in scores.items():
                for rf, kept, kf, kf0 in soft_curve(fb, f0, sc, rng):
                    soft_rows.append(dict(code=q['n'], noise=q['model'], p=q['p'], basis=q['basis'], decoder=d, score=sname,
                                          shots=n, reject=rf, kept=kept, kept_fail_block=kf, kept_fail_obs0=kf0,
                                          LER_round=per_round(kf / kept, r) if kept else np.nan,
                                          LER0_round=per_round(kf0 / kept, r) if kept else np.nan,
                                          fail_block_all=F, fail_obs0_all=F0))
        if 'relay' in data:
            for d in data:
                if d == 'relay':
                    continue
                common = sorted(set(data[d]) & set(data['relay']))
                if not common:
                    continue
                a = cat(data[d], 'fail_block', common)
                b = cat(data['relay'], 'fail_block', common)
                a0 = cat(data[d], 'fail0', common)
                b0 = cat(data['relay'], 'fail0', common)
                pair_rows.append(dict(code=q['n'], noise=q['model'], p=q['p'], basis=q['basis'], decoder=d, shots=len(a),
                                      fail_dec=int(a.sum()), fail_relay=int(b.sum()),
                                      ratio=(a.sum() / b.sum()) if b.sum() else np.nan,
                                      dec_only=int((a & ~b).sum()), relay_only=int((b & ~a).sum()),
                                      p_value=binom_p(int((a & ~b).sum()), int((b & ~a).sum())),
                                      fail0_dec=int(a0.sum()), fail0_relay=int(b0.sum()),
                                      dec_only0=int((a0 & ~b0).sum()), relay_only0=int((b0 & ~a0).sum()),
                                      p_value0=binom_p(int((a0 & ~b0).sum()), int((b0 & ~a0).sum()))))
        # escalation hybrid: a cheap first decoder on every shot, GARI on the least confident fraction eps of
        # shots (ranked by the first decoder's own free score).  Exact on blocks where both ran.
        for first, second in [(f, s2) for f in ('relay', 'relay1', 'bposd', 'beam8') for s2 in ('gari', 'gari8')]:
            if first not in data or second not in data:
                continue
            common = sorted(set(data[first]) & set(data[second]))
            if not common:
                continue
            fa = cat(data[first], 'fail_block', common)
            fa0 = cat(data[first], 'fail0', common)
            fg = cat(data[second], 'fail_block', common)
            fg0 = cat(data[second], 'fail0', common)
            ca = cat(data[first], 'cpu', common).astype(float)
            cg = cat(data[second], 'cpu', common).astype(float)
            it = cat(data[first], 'iters', common).astype(float)
            cv = cat(data[first], 'conv', common)
            wt = cat(data[first], 'weight', common)
            n = len(fa)
            for sname, sc in (('iters', (~cv) * 1e6 + it), ('weight', (~cv) * 1e6 + wt)):
                order = np.lexsort((rng.random(n), -sc))
                for eps in (0.0, 0.01, 0.03, 0.1, 0.3, 1.0):
                    esc = np.zeros(n, dtype=bool)
                    esc[order[:int(round(eps * n))]] = True
                    hf = np.where(esc, fg, fa)
                    hf0 = np.where(esc, fg0, fa0)
                    hyb_rows.append(dict(code=q['n'], noise=q['model'], p=q['p'], basis=q['basis'], first=first, second=second,
                                         trigger=sname, escalate=eps, shots=n, fail_block=int(hf.sum()),
                                         fail_obs0=int(hf0.sum()), fail_first=int(fa.sum()), fail_gari=int(fg.sum()),
                                         cpu_ms_per_shot=1e3 * (ca.mean() + (cg * esc).mean()),
                                         cpu_ms_first=1e3 * ca.mean(), cpu_ms_gari=1e3 * cg.mean()))
    for name, rows in (('results.csv', res_rows), ('paired.csv', pair_rows), ('soft_free.csv', soft_rows),
                       ('hybrid.csv', hyb_rows)):
        if not rows:
            continue
        with open(os.path.join(D, name), 'w', newline='') as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            for row in rows:
                wr.writerow({k: ('%.6g' % v if isinstance(v, float) else v) for k, v in row.items()})
    print('wrote', len(res_rows), 'result rows,', len(pair_rows), 'paired rows,', len(soft_rows), 'soft rows')


if __name__ == '__main__':
    main()
