#!/usr/bin/env python3
"""R5C port of c25/cult_quick/run_kind.py: exact-T direct Monte Carlo of GSJ's cultivation, one chunk per call.

    python run_cult.py --kind e2e --noise SI1000 --d1 3 --p 0.0005 --seed 90123 --shots 100000000 --max_seconds 3300
                       --out_dir @QCAT_ROOT@/studies/R5C_campaign/cult/out

Same physics and output as run_kind.py (c25/cult_exact pipeline, batch seeds from SeedSequence([seed, d1, p*1e9, b,
noise])), plus --max_seconds: the chunk stops after the first batch that ends past the time budget, so n_total is the
number of attempts actually run (the stopping rule never looks at outcomes). Output <out_dir>/<name>.npz with n_total,
gap (float32), F, n_tau, exact, fbflip, counters and metadata; name = [ic_]<noise>_d<d1>_p<p>_s<seed>.
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pipeline import CultExact  # noqa: E402

DEFAULT_CULT_MODE = {3: 't_world', 5: 't_world'}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--noise', choices=['uniform', 'SI1000'], required=True)
    ap.add_argument('--d1', type=int, choices=[3, 5], required=True)
    ap.add_argument('--p', type=float, required=True)
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--shots', type=int, required=True)
    ap.add_argument('--max_seconds', type=float, default=0.0)
    ap.add_argument('--batch', type=int, default=0)
    ap.add_argument('--checkpoint', type=float, default=600)
    ap.add_argument('--cult_mode', default=None)
    ap.add_argument('--out_dir', required=True)
    ap.add_argument('--kind', default='e2e', choices=['e2e', 'ic'])
    args = ap.parse_args()
    cult_mode = args.cult_mode or DEFAULT_CULT_MODE[args.d1]
    if not args.batch:
        args.batch = 16384 if args.d1 == 3 else 65536
    os.makedirs(args.out_dir, exist_ok=True)
    name = (f'{args.kind}_' if args.kind != 'e2e' else '') + f'{args.noise}_d{args.d1}_p{args.p!r}_s{args.seed}'
    path = os.path.join(args.out_dir, name + '.npz')
    part = os.path.join(args.out_dir, name + '.partial.npz')
    if os.path.exists(path):
        print('exists', path)
        return
    t0 = time.time()
    ce = CultExact(args.kind, args.d1, args.noise, args.p, cult_mode=cult_mode)
    setup = time.time() - t0
    gaps, Fs, ntaus, exs, fbs = [], [], [], [], []
    cnt = dict(n_total=0, n_tau_shots=0, n_prefilter_pass=0, n_exact_run=0, n_exact_accepted=0)
    last_ck = time.time()
    b = 0
    t1 = time.time()
    stopped = False

    def save(fn):
        np.savez_compressed(fn,
                 n_total=np.int64(cnt['n_total']),
                 gap=(np.concatenate(gaps) if gaps else np.zeros(0)).astype(np.float32),
                 F=np.concatenate(Fs) if Fs else np.zeros(0),
                 n_tau=(np.concatenate(ntaus) if ntaus else np.zeros(0)).astype(np.int16),
                 exact=np.concatenate(exs) if exs else np.zeros(0, dtype=bool),
                 fbflip=np.concatenate(fbs) if fbs else np.zeros(0, dtype=bool),
                 n_tau_shots=np.int64(cnt['n_tau_shots']), n_prefilter_pass=np.int64(cnt['n_prefilter_pass']),
                 n_exact_run=np.int64(cnt['n_exact_run']), n_exact_accepted=np.int64(cnt['n_exact_accepted']),
                 seconds=np.float64(time.time() - t1), setup_seconds=np.float64(setup), batches=np.int64(b),
                 stopped_by_time=np.bool_(stopped), shots_requested=np.int64(args.shots),
                 b_target=np.array(ce.b_target), kmax=np.int64(ce.kmax_seen), cult_mode=np.array(cult_mode),
                 noise=np.array(args.noise), d1=np.int64(args.d1), p=np.float64(args.p), seed=np.int64(args.seed),
                 kind=np.array(args.kind))

    while cnt['n_total'] < args.shots:
        if args.max_seconds and time.time() - t0 > args.max_seconds:
            stopped = True
            break
        B = min(args.batch, args.shots - cnt['n_total'])
        bseed = int(np.random.SeedSequence([args.seed, args.d1, int(round(args.p * 1e9)), b,
                                            0 if args.noise == 'uniform' else 1]).generate_state(1)[0] & 0x7fffffff)
        r = ce.sample_batch(B, seed=bseed)
        gaps.append(r['gap'])
        Fs.append(r['F'])
        ntaus.append(r['n_tau'])
        exs.append(r['exact'])
        fbs.append(r['fbflip'])
        for k in cnt:
            cnt[k] += int(r[k])
        b += 1
        if time.time() - last_ck > args.checkpoint:
            save(part)
            last_ck = time.time()
    save(path + '.tmp.npz')
    os.replace(path + '.tmp.npz', path)
    n_acc = sum(len(g) for g in gaps)
    print(f'{name}: n_total={cnt["n_total"]} accepted={n_acc} exact_run={cnt["n_exact_run"]} '
          f'exact_accepted={cnt["n_exact_accepted"]} seconds={time.time() - t1:.1f} '
          f'({cnt["n_total"] / max(time.time() - t1, 1e-9):.1f} shots/s) setup={setup:.1f}s stopped_by_time={stopped} -> {path}',
          flush=True)


if __name__ == '__main__':
    main()
