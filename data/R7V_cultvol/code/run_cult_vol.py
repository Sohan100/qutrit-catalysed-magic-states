#!/usr/bin/env python3
"""R7V driver: run_cult.py (R5C port of run_kind.py) with per-attempt volume accounting.

    python run_cult_vol.py --noise SI1000 --d1 3 --p 0.0005 --seed 90123 --shots 212992 --out_dir <dir> [--src <cult src>]

Same physics, batch seeds and output keys as run_cult.py (n_total, gap, F, n_tau, exact, fbflip, counters,
metadata), from CultExactVol, whose outputs equal CultExact's for the same seed.  Extra keys:
    hist (4, nrec+1)       stop record histogram per category (tau0, exact, proved, simulated), bin nrec = end
    vol_qt_total / _inj / _cult / _esc (nrec+1)   qubit-ticks of an attempt stopping at each record (bin nrec = end)
    vol_gsj_cost (nrec+1)  GSJ's qubit-layers of the same attempt (GSJ stops only at its -9 detectors)
    vol_rec_tick, vol_tpr, vol_t_end, vol_t_inj, vol_t_cult, n_proved, n_vol_sim, n_vol_sim_bigreg, n_minus1,
    kmax_old (parent's runs), kmax_extra (extra runs), t_vol_sim (seconds in the extra runs)
Mean qudit-rounds per attempt = sum(hist.sum(0) * vol_qt_total) / n_total / vol_tpr.
--src: the cultivation source folder (default: env CULT_SRC, else ../../R5C_campaign/cult/cult/src next to this
file, else the cloud c25/cult_exact/src).
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def find_src(arg):
    for c in (arg, os.environ.get('CULT_SRC'), os.path.join(HERE, '..', '..', 'R5C_campaign', 'cult', 'cult', 'src'),
              '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/cult_exact/src'):
        if c and os.path.exists(os.path.join(c, 'pipeline.py')):
            return os.path.abspath(c)
    raise SystemExit('cultivation source folder not found')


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
    ap.add_argument('--kind', default='e2e', choices=['e2e'])
    ap.add_argument('--src', default=None)
    args = ap.parse_args()
    src = find_src(args.src)
    sys.path.insert(0, src)
    sys.path.insert(0, HERE)
    from cultvol import CultExactVol  # noqa: E402
    from volmap import VolMap, stage_record_counts  # noqa: E402
    cult_mode = args.cult_mode or DEFAULT_CULT_MODE[args.d1]
    if not args.batch:
        args.batch = 16384 if args.d1 == 3 else 65536
    os.makedirs(args.out_dir, exist_ok=True)
    name = f'{args.noise}_d{args.d1}_p{args.p!r}_s{args.seed}'
    path = os.path.join(args.out_dir, name + '.npz')
    part = os.path.join(args.out_dir, name + '.partial.npz')
    if os.path.exists(path):
        print('exists', path)
        return
    t0 = time.time()
    ce = CultExactVol(args.kind, args.d1, args.noise, args.p, cult_mode=cult_mode)
    ni, nc, _ = stage_record_counts(args.kind, args.d1)
    vm = VolMap(ce.fs.stream, args.noise, ce.prog.nrec, ce.ps_mask, ni, nc)
    setup = time.time() - t0
    nrec = ce.prog.nrec
    gaps, Fs, ntaus, exs, fbs = [], [], [], [], []
    cnt = dict(n_total=0, n_tau_shots=0, n_prefilter_pass=0, n_exact_run=0, n_exact_accepted=0)
    vcnt = dict(n_proved=0, n_vol_sim=0, n_vol_sim_bigreg=0, n_minus1=0)
    t_vol_sim = 0.0
    hist = np.zeros((4, nrec + 1), dtype=np.int64)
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
                 kind=np.array(args.kind),
                 hist=hist, vol_qt_total=vm.qt_total, vol_qt_inj=vm.qt_inj, vol_qt_cult=vm.qt_cult,
                 vol_qt_esc=vm.qt_esc, vol_gsj_cost=vm.gsj_cost, vol_rec_tick=vm.rec_tick, vol_tpr=np.float64(vm.tpr),
                 vol_t_end=np.int64(vm.t_end), vol_t_inj=np.int64(vm.t_inj), vol_t_cult=np.int64(vm.t_cult),
                 vol_live=vm.live, vol_summary=np.array(json.dumps(vm.summary())),
                 n_proved=np.int64(vcnt['n_proved']), n_vol_sim=np.int64(vcnt['n_vol_sim']),
                 n_vol_sim_bigreg=np.int64(vcnt['n_vol_sim_bigreg']), n_minus1=np.int64(vcnt['n_minus1']),
                 kmax_old=np.int64(ce.kmax_old), kmax_extra=np.int64(ce.kmax_extra), t_vol_sim=np.float64(t_vol_sim),
                 vol_src=np.array(src))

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
        for k in vcnt:
            vcnt[k] += int(r[k])
        t_vol_sim += float(r['t_vol_sim'])
        hist += r['hist']
        b += 1
        if time.time() - last_ck > args.checkpoint:
            save(part)
            last_ck = time.time()
    save(path + '.tmp.npz')
    os.replace(path + '.tmp.npz', path)
    n_acc = sum(len(g) for g in gaps)
    h = hist.sum(axis=0)
    qr = float((h * vm.qt_total).sum()) / max(cnt['n_total'], 1) / vm.tpr
    print(f'{name}: n_total={cnt["n_total"]} accepted={n_acc} exact_run={cnt["n_exact_run"]} '
          f'exact_accepted={cnt["n_exact_accepted"]} proved={vcnt["n_proved"]} vol_sim={vcnt["n_vol_sim"]} '
          f'qudit_rounds_per_attempt={qr:.2f} seconds={time.time() - t1:.1f} (vol_sim {t_vol_sim:.1f}) '
          f'({cnt["n_total"] / max(time.time() - t1, 1e-9):.1f} shots/s) setup={setup:.1f}s '
          f'stopped_by_time={stopped} -> {path}', flush=True)


if __name__ == '__main__':
    main()
