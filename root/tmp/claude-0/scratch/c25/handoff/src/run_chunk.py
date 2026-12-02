"""Hand-off of one pass chunk (agent G12).

    python3 run_chunk.py set2 <pir_pass> <chunk_stem> <out.npz> [seed] [--no-redecode] [--limit N]
    python3 run_chunk.py set1 <pir_pass> <accepted.jsonl(.gz)> <out.npz> [seed] --engine <engine.json> [--limit N]

set2: <chunk_stem>.jsonl(.gz), .jsonl.bb6.npz, .engine.json of a production chunk (s2/prod or c25/prod layout).
set1: the strict-accepted rows of an engine run (st == 'accepted'), streamed in batches of 50000.

Output npz (one row per pass shot that passed the catalyst-side checks):
  n_total                  pass attempts of the chunk (engine agg.shots)
  idx, shot                row index among the OK shots of the pass decode, engine shot id
  est_pass0, F_pass0       pass-only acceptance score and fidelity (no growth, stored decode)
  ps_src, ps_cat           hand-off source rounds R_j vs R_{j-1} fired / cat parities mu_j vs mu_{j+1} fired
  cat_ok, lab_zero         the cat parities equal the target decoder's crossing labels / the labels are zero
  dpz0, dpx0, eqz, eqx     D' = 0 per sector (Z checks: R_0, X checks: readout), D' = D_final per sector
  gapX_t, gapZ_t, est_t    target complementary gaps (dB) and 0.75 q(gapX) + q(gapZ), q(g) = 1/(1+10^(g/10))
  <rule>_acc               hand-off acceptance of the rule (simple | better) before the pass light-shot rule
  <rule>_F                 exact output fidelity after both decoders (nan where not accepted)
  <rule>_est_pass          pass score with the rule's final round (inf: rejected)
  <rule>_est               est_pass + est_t, the acceptance score of the composed protocol (inf: rejected)
  <rule>_redec             1 where the pass was re-decoded
  <rule>_Vmain, <rule>_ncat   per pass-OK shot: live qubit-ticks of the main hand-off circuit up to the rule's first
                           rejecting event (the whole circuit if none) and the number of cats it consumed
  fac_attempts, fac_ok     cat factory attempts and verified cats used for this chunk
  V_cat_ticks, TPR         qubit-ticks per verified cat (factory attempts included), compiled ticks per round
  V_handoff_rounds         hand-off qubit-rounds per pass-OK attempt without early stopping (main circuit + r cats)
  t_load, t_sim, t_dec, t_redec   seconds
Set 1 (compact): the accepted shots' <rule>_est, <rule>_bad, gaps, counters, and <rule>_Vmain_sum, <rule>_ncat_sum over
all pass-OK shots.  Volume per accepted output of a rule at a cut:
  (N_total EV_pass + sum over pass-OK shots of (Vmain + ncat V_cat_ticks) / TPR) / N_acc(cut).
"""
import gzip, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hsim  # noqa: E402
from post.decoders import fidelity  # noqa: E402

CIRC = os.environ.get('HANDOFF_CIRC', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/circ')
TPR = {'SI1000': 11.0, 'SD6': 6.0}


class Batch:
    pass


def set1_batches(path, n_total, size=50000, limit=None):
    op = gzip.open if path.endswith('.gz') else open
    rows = []
    done = 0
    def make(rows):
        b = Batch()
        n = len(rows)
        b.n_total = n_total
        b.fx = np.array([hsim.bits(d['fx']) for d in rows], dtype=np.uint8).reshape(n, -1)
        b.fz = np.array([hsim.bits(d['fz']) for d in rows], dtype=np.uint8).reshape(n, -1)
        b.psi = np.array([[d['psi'][0] + 1j * d['psi'][1], d['psi'][2] + 1j * d['psi'][3]] for d in rows]).reshape(-1, 2)
        b.F = np.array([d.get('F', np.nan) for d in rows], dtype=float)
        b.shot = np.array([d.get('s', -1) for d in rows])
        b.det = [[] for _ in range(n)]
        b.predX = np.zeros(n, np.uint8); b.predZ = np.zeros(n, np.uint8); b.est = np.zeros(n)
        return b
    with op(path, 'rt') as fh:
        for line in fh:
            if '"accepted"' not in line:
                continue
            d = json.loads(line)
            if d.get('st') != 'accepted':
                continue
            rows.append(d)
            if limit and done + len(rows) >= limit:
                break
            if len(rows) >= size:
                b = make(rows); b.idx = np.arange(done, done + len(rows)); done += len(rows); rows = []
                yield b
    if rows:
        b = make(rows); b.idx = np.arange(done, done + len(rows))
        yield b


def process_batch(H, shots, kind, pir, p, seed, redecode, state):
    o = H.process(shots, seed)
    M = hsim.rule_masks(o)
    res = dict(idx=o['idx'], shot=o['shot'], est_pass0=shots.est, F_pass0=shots.F,
               ps_src=o['ps_src'], ps_cat=o['ps_cat'], dpz0=~o['dp_z'].any(1), dpx0=~o['dp_x'].any(1),
               eqz=~(o['dp_z'] ^ o['dfin_z']).any(1), eqx=~(o['dp_x'] ^ o['dfin_x']).any(1),
               gapX_t=o['gapX_t'], gapZ_t=o['gapZ_t'], est_t=o['est_t'], cat_ok=o['cat_ok'], lab_zero=o['lab_zero'])
    for rule in ('simple', 'better'):
        res[rule + '_Vmain'] = o[rule + '_Vmain'].astype(np.int64); res[rule + '_ncat'] = o[rule + '_ncat']
    state['t_sim'] += o['timing'][0]; state['t_dec'] += o['timing'][1]
    for rule, m in M.items():
        acc = m['acc']
        predX = shots.predX.copy(); predZ = shots.predZ.copy()
        if kind == 'set2':
            pwX = shots.pwX.copy(); pwZ = shots.pwZ.copy(); wX = shots.wX.copy(); wZ = shots.wZ.copy()
        redec = np.zeros(len(acc), dtype=np.uint8)
        valid = acc.copy()
        for sec, keep, fin_ids, dp in (('X', m['keepX'], H.fin_z, o['dp_z']), ('Z', m['keepZ'], H.fin_x, o['dp_x'])):
            need = np.flatnonzero(acc & ~keep)
            if not len(need):
                continue
            if kind != 'set2' or not redecode:
                valid[need] = False
                continue
            if state.get('R') is None:
                import hredecode
                state['R'] = hredecode.ReDecoder(pir, p)
            R = state['R']
            import hredecode
            t1 = time.time()
            newfin = np.zeros((len(need), dp.shape[1]), dtype=np.uint8) if m['newfin'][sec] == 'zero' else dp[need]
            W, Z = R.decode([shots.det[i] for i in need], sec, fin_ids, newfin)
            state['t_redec'] += time.time() - t1
            pred, pw = hredecode.summarize(W, Z)
            if sec == 'X':
                predX[need] = pred; pwX[need] = pw; wX[need] = W
            else:
                predZ[need] = pred; pwZ[need] = pw; wZ[need] = W
            redec[need] = 1
        est_pass = hsim.est_bb(pwX, pwZ, wX, wZ, shots.W) if kind == 'set2' else np.zeros(len(acc))
        F = fidelity(shots.psi, o['a_h'] ^ predX, o['b_h'] ^ predZ)
        ok = valid & np.isfinite(est_pass)
        res[rule + '_acc'] = acc
        res[rule + '_F'] = np.where(ok, F, np.nan)
        res[rule + '_est_pass'] = np.where(valid, est_pass, np.inf)
        res[rule + '_est'] = np.where(ok, est_pass + o['est_t'], np.inf)
        res[rule + '_redec'] = redec
    return res


def main():
    if os.path.exists('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/HOLD'):
        print('hand-off held (HOLD file present)', flush=True)
        sys.exit(3)
    a = sys.argv[1:]
    kind, pir, src, out = a[0], a[1], a[2], a[3]
    seed = int(a[4]) if len(a) > 4 and not a[4].startswith('--') else 1
    redecode = '--no-redecode' not in a
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
    p = float(os.path.basename(pir)[:-4].rsplit('_', 1)[1])
    t0 = time.time()
    H = hsim.Handoff(pir, CIRC, verbose=False)
    state = dict(t_sim=0.0, t_dec=0.0, t_redec=0.0, R=None)
    parts = []
    if kind == 'set2':
        shots = hsim.PassShotsBB(src, limit=limit)
        n_total = shots.n_total
        t_load = time.time() - t0
        parts.append(process_batch(H, shots, kind, pir, p, seed, redecode, state))
    else:
        n_total = int(json.load(open(a[a.index('--engine') + 1]))['agg']['shots'])
        t_load = 0.0
        for k, b in enumerate(set1_batches(src, n_total, limit=limit)):
            b.W = None
            full = process_batch(H, b, kind, pir, p, seed * 1000 + k, redecode, state)
            # compact per batch (millions of rows): the accepted shots of each rule and counters
            c = dict(n_ok=np.array([len(full['idx'])]), n_ps_src=np.array([int(full['ps_src'].sum())]),
                     n_ps_cat=np.array([int(full['ps_cat'].sum())]),
                     n_ps_any=np.array([int((full['ps_src'] | full['ps_cat']).sum())]),
                     n_cat_mismatch=np.array([int((~full['ps_src'] & ~full['cat_ok']).sum())]),
                     pass_bad=(1 - full['F_pass0'])[1 - full['F_pass0'] > 1e-6])
            for rule in ('simple', 'better'):
                c[rule + '_Vmain_sum'] = np.array([int(full[rule + '_Vmain'].sum())])
                c[rule + '_ncat_sum'] = np.array([int(full[rule + '_ncat'].sum())])
                ok = np.isfinite(full[rule + '_est'])
                c[rule + '_est'] = full[rule + '_est'][ok].astype(np.float32)
                c[rule + '_bad'] = (1 - full[rule + '_F'][ok]).astype(np.float32)
                c[rule + '_gapX_t'] = full['gapX_t'][ok].astype(np.float32)
                c[rule + '_gapZ_t'] = full['gapZ_t'][ok].astype(np.float32)
            parts.append(c)
            del full
            print('  batch %d: %d shots' % (k, len(b.idx)), flush=True)
    res = {key: np.concatenate([q[key] for q in parts]) for key in parts[0]}
    if kind == 'set1':
        for key in ('n_ok', 'n_ps_src', 'n_ps_cat', 'n_ps_any', 'n_cat_mismatch', 'simple_Vmain_sum', 'simple_ncat_sum',
                    'better_Vmain_sum', 'better_ncat_sum'):
            res[key] = int(res[key].sum())
        for rule in ('simple', 'better'):
            res[rule + '_n_acc'] = len(res[rule + '_est'])
        res['compact'] = 1
    m = H.meta
    fac_rate = H.fac_stats[1] / max(1, H.fac_stats[0])
    V = (m['qubit_ticks'] + m['r'] * m['factory']['qubit_ticks'] / max(fac_rate, 1e-9)) / TPR[m['noise']]
    res.update(n_total=n_total, fac_attempts=H.fac_stats[0], fac_ok=H.fac_stats[1], V_handoff_rounds=V,
               V_cat_ticks=m['factory']['qubit_ticks'] / max(fac_rate, 1e-9), TPR=TPR[m['noise']],
               V_main_full_ticks=int(H.cum[-1]), r=m['r'], d_eff=m['d_eff'], cat_key=m['cat_key'],
               gap_kappa_db=H.dec.gap_kappa_db,
               t_load=t_load, t_sim=state['t_sim'], t_dec=state['t_dec'], t_redec=state['t_redec'],
               t_total=time.time() - t0)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    np.savez(out, **res)
    if kind == 'set1':
        print('%s: %d strict-accepted pass shots of %d attempts; hand-off PS src %d cat %d; accepted %d; factory yield '
              '%.3f; V_handoff %.0f qubit-rounds; sim %.0fs dec %.0fs total %.0fs' % (
                  os.path.basename(out), res['n_ok'], n_total, res['n_ps_src'], res['n_ps_cat'], res['simple_n_acc'],
                  fac_rate, V, state['t_sim'], state['t_dec'], time.time() - t0), flush=True)
        return
    S = len(res['idx'])
    print('%s: %d pass-OK shots of %d attempts; hand-off PS src %.4f cat %.4f; simple acc %d (redec %d), better acc %d '
          '(redec %d); factory yield %.3f; V_handoff %.0f qubit-rounds; load %.0fs sim %.0fs dec %.0fs redec %.0fs '
          'total %.0fs' % (
              os.path.basename(out), S, n_total, res['ps_src'].mean(), res['ps_cat'].mean(),
              np.isfinite(res['simple_est']).sum(), res['simple_redec'].sum(), np.isfinite(res['better_est']).sum(),
              res['better_redec'].sum(), fac_rate, V, t_load, state['t_sim'], state['t_dec'], state['t_redec'],
              time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
