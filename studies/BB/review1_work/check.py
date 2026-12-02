"""Reviewer checks (read-only on studies/BB/decoders): shot seeds, shared blocks, DEM projection, noise census."""
import sys, os, json, glob, hashlib
sys.dont_write_bytecode = True
import numpy as np
import scipy.sparse as sp
import stim
D = '@QCAT_ROOT@/studies/BB/decoders'

def seed_of(stem, block):
    h = int(hashlib.sha256(stem.encode()).hexdigest()[:8], 16)
    return (h * 1000003 + block) % (2 ** 63)

def mats(dem):
    out = {}
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        p = inst.args_copy()[0]
        dets, obs = [], []
        for t in inst.targets_copy():
            if t.is_relative_detector_id(): dets.append(t.val)
            elif t.is_logical_observable_id(): obs.append(t.val)
        out.setdefault('list', []).append((tuple(sorted(dets)), tuple(sorted(obs)), p))
    return out['list']

def xor_p(a, b):
    return a * (1 - b) + b * (1 - a)

def dem_projection(stem):
    z = np.load(os.path.join(D, 'dem', stem + '.npz'))
    typ = z['typ']; zsel = z['zsel']
    basis = stem.split('_')[2]
    mtyp = 0 if basis == 'Z' else 1
    assert np.array_equal(zsel, np.flatnonzero(typ == mtyp))
    pos = -np.ones(len(typ), dtype=int); pos[zsel] = np.arange(len(zsel))
    full = stim.DetectorErrorModel.from_file(os.path.join(D, 'dem', stem + '.full.dem'))
    proj = {}
    nfull = 0
    for dets, obs, p in mats(full):
        nfull += 1
        zd = tuple(sorted(int(pos[d]) for d in dets if pos[d] >= 0))
        if not zd and not obs:
            continue
        key = (zd, obs)
        proj[key] = xor_p(proj.get(key, 0.0), p)
    split = stim.DetectorErrorModel.from_file(os.path.join(D, 'dem', stem + '.Z.dem'))
    sp_ = {}
    for dets, obs, p in mats(split):
        sp_[(dets, obs)] = xor_p(sp_.get((dets, obs), 0.0), p)
    und = [k for k in proj if not k[0]]
    keys = set(proj) | set(sp_)
    worst = 0.0; miss = 0
    for k in keys:
        a, b = proj.get(k, 0.0), sp_.get(k, 0.0)
        if (a == 0) != (b == 0):
            miss += 1
        if max(a, b) > 0:
            worst = max(worst, abs(a - b) / max(a, b))
    # compare with the npz matrices used by the BP decoders
    H = sp.csc_matrix((np.ones(len(z['H_indices'])), z['H_indices'], z['H_indptr']), shape=tuple(z['H_shape']))
    L = z['L']; pri = z['priors']
    worst2 = 0.0; miss2 = 0
    for j in range(H.shape[1]):
        k = (tuple(sorted(H.indices[H.indptr[j]:H.indptr[j+1]].tolist())), tuple(np.flatnonzero(L[:, j]).tolist()))
        if k not in sp_:
            miss2 += 1
        else:
            worst2 = max(worst2, abs(sp_[k] - pri[j]) / pri[j])
    return dict(stem=stem, full_mech=nfull, proj_mech=len(proj), split_mech=len(sp_), npz_cols=H.shape[1],
                undetectable_logical=len(und), key_mismatch=miss, max_rel_dp=worst, npz_missing=miss2,
                npz_max_rel_dp=worst2)

def census(path):
    c = stim.Circuit.from_file(path)
    from collections import Counter
    cnt = Counter()
    for inst in c.flattened():
        a = inst.gate_args_copy()
        if inst.name in ('DEPOLARIZE1', 'DEPOLARIZE2', 'X_ERROR', 'Z_ERROR', 'Y_ERROR', 'PAULI_CHANNEL_1', 'PAULI_CHANNEL_2'):
            k = 2 if inst.name in ('DEPOLARIZE2', 'PAULI_CHANNEL_2') else 1
            cnt[(inst.name, tuple(round(x, 10) for x in a))] += len(inst.targets_copy()) // k
    g = Counter(inst.name for inst in c.flattened() if not inst.gate_args_copy() or inst.name in ('M','MX','MR'))
    return dict(noise={'%s%s' % k: v for k, v in sorted(cnt.items())},
                gates={k: v for k, v in g.items() if k not in ('DETECTOR', 'OBSERVABLE_INCLUDE', 'QUBIT_COORDS')})

def blocks(stem, dec):
    return sorted(int(os.path.basename(f)[1:5]) for f in glob.glob(os.path.join(D, 'out', stem, dec, 'b*.npz')))

def paired(stem, a, b):
    ba, bb = set(blocks(stem, a)), set(blocks(stem, b))
    sh = sorted(ba & bb)
    fa = fb = oa = ob = n = 0
    for blk in sh:
        A = np.load(os.path.join(D, 'out', stem, a, 'b%04d.npz' % blk))
        B = np.load(os.path.join(D, 'out', stem, b, 'b%04d.npz' % blk))
        x, y = A['fail_block'], B['fail_block']
        fa += int(x.sum()); fb += int(y.sum()); oa += int((x & ~y).sum()); ob += int((y & ~x).sum()); n += len(x)
    return dict(stem=stem, a=a, b=b, shared_blocks=len(sh), shots=n, fail_a=fa, fail_b=fb, only_a=oa, only_b=ob)

if __name__ == '__main__':
    # 1. seeds of every shot block
    bad = 0; seeds = []
    for d in sorted(glob.glob(os.path.join(D, 'shots', '*'))):
        stem = os.path.basename(d)
        for f in sorted(glob.glob(os.path.join(d, 'b*.npz'))):
            blk = int(os.path.basename(f)[1:5])
            s = int(np.load(f)['seed'])
            seeds.append(s)
            if s != seed_of(stem, blk):
                bad += 1
    print('shot files', len(seeds), 'unique seeds', len(set(seeds)), 'seed mismatches', bad, flush=True)
    # 2. per-point block coverage and a couple of paired recounts
    for d in sorted(glob.glob(os.path.join(D, 'out', '*'))):
        stem = os.path.basename(d)
        print(stem, {dec: len(blocks(stem, dec)) for dec in sorted(os.listdir(d))}, flush=True)
    for stem, a in [('bb72_r6_Z_SD6_0.002', 'gari8'), ('bb72_r6_Z_SD6_0.001', 'gari8'), ('bb72_r6_Z_SI1000_0.002', 'gari8'),
                    ('bb72_r6_Z_SI1000_0.001', 'gari8'), ('bb144_r12_Z_SD6_0.004', 'gari8'), ('bb72_r6_Z_SD6_0.003', 'gari'),
                    ('bb72_r6_Z_SD6_0.002', 'tess'), ('bb144_r12_Z_SD6_0.004', 'tess')]:
        print(paired(stem, a, 'relay'), flush=True)
    # 3. GARI settings recorded in its outputs
    for stem in ['bb72_r6_Z_SD6_0.002', 'bb72_r6_Z_SI1000_0.002', 'bb144_r12_Z_SD6_0.004', 'bb72_r6_X_SD6_0.002']:
        f = sorted(glob.glob(os.path.join(D, 'out', stem, 'gari8', 'b*.npz')))[0]
        print(stem, 'gari8 settings', str(np.load(f)['settings']), flush=True)
        g = os.path.join(D, 'out', stem, 'relay')
        f = sorted(glob.glob(os.path.join(g, 'b*.npz')))[0]
        print(stem, 'relay settings', str(np.load(f)['settings']), flush=True)
    # 4. DEM projection: full DEM restricted to memory-basis detectors == split DEM == npz matrices
    for stem in ['bb72_r6_Z_SD6_0.002', 'bb72_r6_Z_SI1000_0.002', 'bb72_r6_X_SD6_0.002', 'bb144_r12_Z_SD6_0.004']:
        print(dem_projection(stem), flush=True)
    # 5. noise census
    for stem in ['bb72_r6_Z_SD6_0.002', 'bb72_r6_Z_SI1000_0.002']:
        print(stem, json.dumps(census(os.path.join(D, 'circuits', stem + '.full.stim'))), flush=True)
