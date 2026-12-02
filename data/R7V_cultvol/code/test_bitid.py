"""Old (pipeline.CultExact.sample_batch) against new (CultExactVol.sample_batch) on the same object and seeds."""
import sys, time, json, os
_HERE = os.path.dirname(os.path.abspath(__file__))
SRC = next(c for c in (os.environ.get('CULT_SRC'), os.path.join(_HERE, '..', '..', 'R5C_campaign', 'cult', 'cult', 'src'),
                       '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/cult_exact/src') if c and os.path.exists(os.path.join(c, 'pipeline.py')))
sys.path.insert(0, SRC)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pipeline import CultExact
from cultvol import CultExactVol
d1, noise, p, nb = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
B = int(sys.argv[5]) if len(sys.argv) > 5 else (16384 if d1 == 3 else 65536)
seed0 = int(sys.argv[6]) if len(sys.argv) > 6 else 1
t0 = time.time()
ce = CultExactVol('e2e', d1, noise, p, cult_mode='t_world')
print('setup %.1f s nT %d nps %d nrec %d' % (time.time() - t0, ce.nT, len(ce.ps_idx), ce.prog.nrec), flush=True)
keys = ['gap', 'F', 'n_tau', 'exact', 'fbflip']
cnts = ['n_total', 'n_tau_shots', 'n_prefilter_pass', 'n_exact_run', 'n_exact_accepted', 'n_acc0']
tot = dict(t_old=0.0, t_new=0.0, proved=0, sim=0, bigreg=0, minus1=0, tau=0, pref=0, n=0, acc=0)
allsame = True
for b in range(nb):
    bseed = int(np.random.SeedSequence([seed0, d1, int(round(p * 1e9)), b, 0 if noise == 'uniform' else 1]).generate_state(1)[0] & 0x7fffffff)
    t1 = time.time(); r0 = CultExact.sample_batch(ce, B, seed=bseed); t2 = time.time()
    r1 = ce.sample_batch(B, seed=bseed, per_attempt=True); t3 = time.time()
    same = all(np.array_equal(r0[k], r1[k]) and r0[k].dtype == r1[k].dtype for k in keys) and all(r0[k] == r1[k] for k in cnts)
    allsame &= same
    tot['t_old'] += t2 - t1; tot['t_new'] += t3 - t2
    tot['proved'] += r1['n_proved']; tot['sim'] += r1['n_vol_sim']; tot['bigreg'] += r1['n_vol_sim_bigreg']
    tot['minus1'] += r1['n_minus1']; tot['tau'] += r1['n_tau_shots']; tot['pref'] += r1['n_prefilter_pass']
    tot['n'] += B; tot['acc'] += len(r1['gap'])
    print('batch %d same=%s old %.1fs new %.1fs tau %d pref %d proved %d sim %d bigreg %d acc %d' % (
        b, same, t2 - t1, t3 - t2, r1['n_tau_shots'], r1['n_prefilter_pass'], r1['n_proved'], r1['n_vol_sim'],
        r1['n_vol_sim_bigreg'], len(r1['gap'])), flush=True)
print('ALLSAME', allsame, json.dumps(tot), 'kmax_old', ce.kmax_old, 'kmax_extra', ce.kmax_extra)
