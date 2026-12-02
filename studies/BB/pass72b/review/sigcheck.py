"""Reviewer: engine against mirror DEM, one fault at a time.

For each location of a PIR in [lo, hi) and each Pauli of its channel, the engine's single mode (abort=0, one draw,
dump=1) gives the detectors, the final frames and the output state. For every shot that the catalyst rule accepts
(no PS detector, tl2s, final syndrome zero, lambda = 1) we form the mirror syndrome and the true class (the
correction c = c0 + 2 c1 with F = 1), and look them up among the mechanisms of the joint mirror DEM:
  empty:     no mirror detector, true class 0 (fine) or not 0 (an undetected logical);
  match:     a DEM mechanism has exactly these detectors and these observable flips;
  obs_diff:  a DEM mechanism has exactly these detectors, but none with these observable flips;
  missing:   no DEM mechanism has exactly these detectors (the decoder needs two or more mechanisms).
Every fault also gets its rate r_f, the part of the circuit it hits (census72.py's parts, plus colz for the colz
Z-check ancillas during the gates) and, for the per-signature comparison, its signature key. Saves per fault: loc, k,
Pauli, status code, true class, packed syndrome, and the rate, for the fault-list analysis of failures.

    python sigcheck.py <pir> <q> <lo> <hi> <seed> <out.npz>
"""
import collections
import json
import os
import subprocess
import sys
import time

import numpy as np

CODE = '@QCAT_ROOT@/studies/BB/pass72b/code'
sys.path.insert(0, CODE)
from accept72 import Rows  # noqa: E402
from mirror72 import JointMirror  # noqa: E402
from post.decoders import fidelity  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'
NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
NPAULI = dict(QDEP1=3, QDEP2=15, QXERR=1, QZERR=1, TDEP1=8, TDEP2=80, TXERR=2, TZERR=2, HDEP2=35)
PAIR = ('QDEP2', 'TDEP2', 'HDEP2')


def locations(pir):
    locs = []
    tick = -1
    for L in open(pir):
        s = L.split()
        if not s:
            continue
        if s[0] == 'TICK':
            tick += 1
        if s[0] in NOISE:
            rate = float(s[1])
            tg = [int(x) for x in s[2:]]
            ar = 2 if s[0] in PAIR else 1
            for k in range(0, len(tg), ar):
                locs.append((s[0], rate, tuple(tg[k:k + ar]), tick))
    return locs


def part(op, q, tick, qn, tn, column, gates, zmid):
    if op in ('TDEP1', 'TXERR', 'TZERR', 'TDEP2'):
        return 'catalyst'
    if op == 'HDEP2':
        return 'CC'
    names = [qn[x] for x in q]
    if any(n.startswith('p_c') for n in names):
        return 'copies'
    if any(x in column for x in q):
        return 'column'
    ing = gates[0] <= tick < gates[1] and not (zmid[0] <= tick < zmid[1])
    if any(n.startswith('o_z') for n in names):
        return 'Z anc, gates (colz)' if ing else 'Z anc, rounds'
    if any(n.startswith('o_x') for n in names):
        return 'X anc'
    if all(n.startswith('o_d') for n in names):
        return 'outer data, gates' if ing else 'outer data, rounds'
    return 'other'


def dem_index(dem):
    idx = collections.defaultdict(list)
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        c = (1 if 0 in obs else 0) + (2 if 1 in obs else 0)
        idx[tuple(sorted(dets))].append((inst.args_copy()[0], c))
    return idx


def main():
    pir, q, lo, hi, seed, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), \
        int(sys.argv[5]), sys.argv[6]
    t0 = time.time()
    meta = json.load(open(pir[:-4] + '.meta.json'))
    prot = json.load(open(pir[:-4] + '.protocol.json'))
    ph = {x['name']: x for x in prot['phases']}
    tick_orig = meta['tick_orig']
    # phases are in original ticks; locations carry compiled ticks
    to = np.array(tick_orig)
    gates = (int(np.searchsorted(to, ph['gates']['t0'])), int(np.searchsorted(to, ph['gates']['t1'])))
    zmid = (int(np.searchsorted(to, ph['zmid_rounds']['t0'])), int(np.searchsorted(to, ph['zmid_rounds']['t1'])))
    column = set()
    for L in open(pir):
        s = L.split()
        if s and s[0] == 'BRANCHQ':
            column.add(int(s[2]))
        if s and s[0] == 'TICK' and False:
            break
    locs = locations(pir)
    qn, tn = meta['qubit_names'], meta['qutrit_names']
    R = Rows(pir)
    M = JointMirror(pir, q)
    idx = dem_index(M.dem())
    raw = out + '.raw.jsonl'
    subprocess.run([ENGINE, pir, 'single', 'samples=1', 'dump=1', 'abort=0', 'seed=%d' % seed, 'loc_lo=%d' % lo,
                    'loc_hi=%d' % hi, 'out=' + raw], capture_output=True, text=True, check=True)
    heads, rows = [], []
    with open(raw) as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                d = json.loads(line.rstrip() + '}')
            heads.append(d)
            rows.append(d['shot'])
    os.remove(raw)
    n = len(rows)
    live = [i for i, r in enumerate(rows) if r.get('st') in ('accepted', 'completed') and 'fin' in r]
    sh = R.load([rows[i] for i in live])
    acc = sh['ok']
    pos = np.array(live)[acc]
    syn = M.syndromes(sh['D'][acc])
    a0, b0 = M.frame_obs(sh['fx'][acc], sh['fz'][acc])
    Fs = np.stack([fidelity(sh['psi'][acc], a0 ^ (c & 1), b0 ^ (c >> 1)) for c in range(4)], axis=1)
    ctrue = Fs.argmax(axis=1)
    Fbest = Fs.max(axis=1)
    loc = np.array([h['loc'] for h in heads])
    kk = np.array([h['k'] for h in heads])
    pau = np.array([h['p'] for h in heads], dtype=np.int16)
    rate = np.array([locs[h['loc']][1] / NPAULI[locs[h['loc']][0]] for h in heads]) if len(heads) else np.zeros(0)
    prt = np.array([part(locs[h['loc']][0], locs[h['loc']][2], locs[h['loc']][3], qn, tn, column, gates, zmid)
                    for h in heads])
    status = np.full(n, -1, dtype=np.int8)       # -1 rejected, 0 empty ok, 1 empty logical, 2 match, 3 obs_diff, 4 missing
    ct_all = np.full(n, -1, dtype=np.int8)
    synall = np.zeros((n, M.nd), dtype=np.uint8)
    demp = np.full(n, np.nan)
    for j, i in enumerate(pos):
        s = syn[j]
        ct_all[i] = ctrue[j]
        synall[i] = s
        key = tuple(np.flatnonzero(s).tolist())
        if not key:
            status[i] = 0 if (ctrue[j] == 0 and Fbest[j] > 1 - 1e-6) else 1
            continue
        if key not in idx:
            status[i] = 4
            continue
        cands = [pc for pc in idx[key] if pc[1] == ctrue[j]]
        if cands:
            status[i] = 2
            demp[i] = cands[0][0]
        else:
            status[i] = 3
            demp[i] = idx[key][0][0]
    np.savez_compressed(out, loc=loc, k=kk, pauli=pau, rate=rate, part=prt, status=status, ctrue=ct_all,
                        Fbest=np.where(status >= 0, 0, np.nan), syn=np.packbits(synall, axis=1), nd=M.nd,
                        demp=demp, lo=lo, hi=hi, seed=seed)
    summ = collections.defaultdict(lambda: collections.Counter())
    for i in range(n):
        summ[prt[i]][int(status[i])] += rate[i]
    print(json.dumps(dict(lo=lo, hi=hi, faults=n, accepted=int(len(pos)),
                          by_status={str(s): int((status == s).sum()) for s in range(-1, 5)},
                          rate_by_part_status={k: {str(s): v for s, v in c.items()} for k, c in summ.items()},
                          seconds=round(time.time() - t0, 1))), flush=True)


if __name__ == '__main__':
    main()
