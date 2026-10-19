"""Stop ticks and volumes per attempt of a set-2a chunk under real-time rejection (agent R3S, round 3).

Pass volume: live qudits per compiled tick (meta live_counts, as s_vol.py / t54bb.py), an attempt stops at its engine
abort tick (CPF flags), at a real-time catalyst rejection, or at the end of the noisy pass.  Factory volume: the
Steane ancilla blocks are counted per block actually consumed (V_factories of make_volf.py spread over the blocks the
engine run consumed: 26 per completed attempt, the slots before the abort tick for an aborted one).

Real-time catalyst stops (slot codes of post/softcat_q.py: -1 empty, j a single column, -2 anything else):
  prod   the qudit rule rejects at the first slot whose code is -2, or that flags a (sector, qutrit) a second time;
  cand   the posterior needs the whole slot pattern: completed attempts run to the end;
  E2     early rejection for the posterior: a (sector, qutrit) flagged in two consecutive slots k-1, k whose first
         slot's coupling precedes the qutrit's first gate-2 CC layer (a persistent error created there is fatal);
         stop at slot k;
  E3     the same with three consecutive slots (stop at the third).
A3 (agent E's restart, as R2J eval3.py): the catalyst preparation slots (CPREP, one per sector) must be quiet; a
preparation that fires restarts alone.  Per attempt it costs the pass volume up to the preparation slots plus their two
blocks, P(quiet) is taken over the completed attempts.
    python3 s_vol2.py <pir> <shots.jsonl[.gz]> <engine.json> <out.npz> [nmax]"""
import sys, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import r4env  # noqa: E402,F401  (protosim tree on the cloud or the laptop)
sys.path.insert(0, HERE)
from post.soft import pir_det_tags
from shots import load_rows
from slots import Slots
from steanepost2 import Timeline

pir, shots_file, engine_json, out = sys.argv[1:5]
nmax = int(sys.argv[5]) if len(sys.argv) > 5 else 0
meta = json.load(open(pir[:-4] + '.meta.json'))
noise = 'SD6' if '_SD6_' in pir else 'SI1000'
TPR = {'SI1000': 11.0, 'SD6': 6.0}[noise]
proto = meta['meta']['protocol'] if 'protocol' in meta['meta'] else meta['meta']
live = np.array(meta['live_counts']).reshape(len(meta['live_counts']), -1).sum(axis=1)
tick_orig = np.array(meta['tick_orig'])
det_tick = np.array(meta['det_tick'])
ideal = [ph for ph in proto.get('phases', []) if ph['name'] == 'ideal_final_round']
t_ideal_orig = ideal[0]['t0'] if ideal else int(tick_orig[-1]) + 1
c_end = int(np.searchsorted(tick_orig, t_ideal_orig))
cum = np.concatenate([[0], np.cumsum(live)]) / TPR
eng = json.load(open(engine_json))['agg']
n_total = int(eng['shots'])
tags = pir_det_tags(pir)
ndet = max(tags) + 1
outer = json.load(open(pir[:-4] + '.outer.json'))
r = load_rows(shots_file, ndet, len(outer['data_ids']))
D = r['D']
S_all = D.shape[0]
n_ab_all = n_total - S_all
(t_abort,) = [int(a) for a in eng['abort_hist']] if eng['abort_hist'] else [c_end]
SL = Slots(pir)
TL = Timeline(pir)
# slots of both sectors in time order: (meta tick, sector, k)
order = sorted([(int(det_tick[ids].max()), s, k) for s in 'XZ' for k, (_, ids) in enumerate(SL.sl[s])])
blocks_before = lambda t: sum(1 for tt, s, k in order if tt <= t and not (s == 'X' and k == SL.K['X'] - 1))
n_blk_full = blocks_before(10 ** 9)            # the final X slot is the transversal readout of the data, no block
n_blk_ab = blocks_before(t_abort)
att = eng['offline_attempts'] / eng['shots']
# factory volume per attempt (make_volf.py) and per block consumed
lines = open(pir).read().split('\n')
blocks = []
cur = None
import re
for l in lines:
    if l.startswith('OFFLINE_BEGIN'):
        cur = dict(ticks=0, qudits=set())
    elif l.startswith('OFFLINE_END'):
        blocks.append(cur)
        cur = None
    elif cur is not None:
        if l.startswith('TICK'):
            cur['ticks'] += 1
        elif l and not l.startswith('#'):
            f = l.split()
            op = f[0]
            args = f[1:]
            if op.startswith('TDEP') or op.startswith('TXERR') or op.startswith('TZERR') or op.startswith('DEP') or 'ERR' in op:
                args = args[1:]
            for a_ in args:
                if re.fullmatch(r'\d+', a_):
                    cur['qudits'].add(int(a_))
per_attempt = sum(len(b['qudits']) * b['ticks'] for b in blocks) / len(blocks) / TPR
Vfac = att * per_attempt                       # per attempt, as s_vol.py
V_blk = Vfac * n_total / (S_all * n_blk_full + n_ab_all * n_blk_ab)

C = SL.codes(D)
CC = SL.colcodes(C)
g2 = TL.g2_first
cpl = TL.det                                    # PIR coupling ticks per sector slot


def stop_ticks():
    t_prod = np.full(S_all, 10 ** 9, dtype=np.int64)
    t_E2 = np.full(S_all, 10 ** 9, dtype=np.int64)
    t_E3 = np.full(S_all, 10 ** 9, dtype=np.int64)
    for s in 'XZ':
        cc = CC[s]
        K = cc.shape[1]
        mt = np.array([int(det_tick[ids].max()) for _, ids in SL.sl[s]])
        seen = np.zeros((S_all, SL.n), dtype=np.int64)
        for k in range(K):
            c = cc[:, k]
            bad = c == -2
            t_prod = np.where(bad, np.minimum(t_prod, mt[k]), t_prod)
            j = np.where(c >= 0, c, 0)
            hit = c >= 0
            rows = np.flatnonzero(hit)
            sec = seen[rows, j[rows]] >= 1
            t_prod[rows[sec]] = np.minimum(t_prod[rows[sec]], mt[k])
            seen[rows, j[rows]] += 1
            if k >= 1:
                pre = (cc[:, k - 1] == c) & hit
                early = np.array([cpl[s][k - 1] < g2[jj] for jj in range(SL.n)])
                e2 = pre & early[j]
                t_E2 = np.where(e2, np.minimum(t_E2, mt[k]), t_E2)
            if k >= 2:
                pre3 = (cc[:, k - 1] == c) & (cc[:, k - 2] == c) & hit
                early = np.array([cpl[s][k - 2] < g2[jj] for jj in range(SL.n)])
                e3 = pre3 & early[j]
                t_E3 = np.where(e3, np.minimum(t_E3, mt[k]), t_E3)
    return t_prod, t_E2, t_E3


t_prod, t_E2, t_E3 = stop_ticks()
prep = [(s, 0) for s in 'XZ']
assert all('CPREP' in tags[int(SL.sl[s][0][1][0])] for s in 'XZ')
quiet = (C['X'][:, 0] == 0) & (C['Z'][:, 0] == 0)
t_prep = max(int(det_tick[SL.sl[s][0][1]].max()) for s in 'XZ')


def vol(tstop):
    """volume of each completed row stopping after tick tstop (10**9: runs to the end)"""
    t = np.minimum(tstop + 1, c_end)
    v = cum[t]
    nb = np.array([blocks_before(x) for x in range(int(det_tick.max()) + 2)])
    nbk = np.where(tstop >= 10 ** 9, n_blk_full, nb[np.minimum(tstop, len(nb) - 1)])
    return v + V_blk * nbk


V_ab_one = cum[min(t_abort + 1, c_end)] + V_blk * n_blk_ab
keep = (r['s'] < nmax) if nmax else np.ones(S_all, bool)
S = int(keep.sum())
NT = nmax if nmax else n_total
n_ab = NT - S
res = dict(n_total=NT, completed=S, aborted=n_ab, V_block=V_blk, n_blk_full=n_blk_full, n_blk_ab=n_blk_ab,
           V_full=float(cum[c_end] + V_blk * n_blk_full), V_abort=float(V_ab_one), t_abort=t_abort, t_prep=t_prep,
           p_quiet=float(quiet[keep].mean()), V_restart=float(cum[min(t_prep + 1, c_end)] + 2 * V_blk))
vrow = {}
for nm, ts in (('prod', t_prod), ('cand', np.full(S_all, 10 ** 9, np.int64)), ('E2', t_E2), ('E3', t_E3)):
    vrow[nm] = vol(ts)
    v = vrow[nm][keep]
    res['EV_' + nm] = float((n_ab * V_ab_one + v.sum()) / NT)
    res['frac_stopped_' + nm] = float((ts[keep] < 10 ** 9).mean())
    # A3: per attempt that passes a quiet preparation (aborted attempts quiet in proportion), plus the restarts
    pq = res['p_quiet']
    res['EV_A3_' + nm] = float((n_ab * pq * V_ab_one + v[quiet[keep]].sum()) / (NT * pq) + (1 - pq) / pq * res['V_restart'])
np.savez(out, t_prod=t_prod, t_E2=t_E2, t_E3=t_E3, quiet=quiet, s=r['s'], **{'v_' + k: v for k, v in vrow.items()},
         **{k: v for k, v in res.items()})
print(json.dumps(res))
