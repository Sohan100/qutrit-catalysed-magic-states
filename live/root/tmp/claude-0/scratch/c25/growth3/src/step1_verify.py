"""Step 1 checks (agent G3): the record format and the two identities the growth relies on.

  A. PIR structure: every outer check has exactly one FINAL detector; it compares the ideal-round record of the check
     with the check's previous record (or stands alone for an X check never measured before); every op from the
     first tick of the ideal final round on is noiseless (no noise line after it).
  B. Engine traces with random fault lists (qubit and qutrit faults, many of them late): for every outer check s,
     record(last noisy round of s) = D_final(s) xor synd_s(fx, fz), and record(ideal round of s) = synd_s(fx, fz).
  C. Real shots: for the X checks (absolute first detector) the xor of the chain detectors before FINAL equals
     D_final xor synd_X(fz).
  D. F identity: the production decoder rerun on a chunk reproduces F of the decoded npz, and F equals
     fidelity(psi, zbar.fx xor pX, xbar.fz xor pZ) with the decoder's predictions.

    python3 step1_verify.py dev17l SI1000 0.001 [ntrace] [chunk_index]
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

NOISE_OPS = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')


def noise_lines(pir):
    out = []
    tick = -1
    for line in open(pir):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        if f[0] == 'TICK':
            tick += 1
            continue
        if f[0] in NOISE_OPS:
            nt = len(f) - 2
            per = 2 if f[0] in ('QDEP2', 'TDEP2', 'HDEP2') else 1
            out.append((f[0], nt // per, tick))
    return out


def check_structure(oi):
    """A: FINAL detectors and a noiseless ideal round."""
    meta = oi.meta
    ph = [x for x in meta['meta']['protocol']['phases'] if x['name'] == 'ideal_final_round'][0]
    t0 = ph['t0']
    tick_orig = meta['tick_orig']
    k0 = min(k for k, t in enumerate(tick_orig) if t >= t0)
    tick = -1
    nnoise_after = 0
    inblock = False
    for line in open(oi.pir):
        f = line.split()
        if not f:
            continue
        if f[0] == 'OFFLINE_BEGIN':
            inblock = True
        elif f[0] == 'OFFLINE_END':
            inblock = False
            continue
        if f[0] == 'TICK':
            if not inblock:          # block-local ticks do not advance the main clock
                tick += 1
            continue
        if tick >= k0 and f[0] in NOISE_OPS:
            nnoise_after += 1
    # ideal-round records: measurement records at compiled ticks >= k0, one per outer check
    ideal = sorted(v[1] for v in oi.final.values())
    rec_q = meta['rec_qudit']
    anc = {}
    for a, q in enumerate(oi.outer['zanc_ids']):
        anc[q] = ('Z', a)
    for a, q in enumerate(oi.outer['xanc_ids']):
        anc[q] = ('X', a)
    ok_anc = all(anc.get(rec_q[v[1]]) == k for k, v in oi.final.items())
    nabs = sum(1 for v in oi.final.values() if v[2] is None)
    return dict(ideal_round_first_compiled_tick=k0, noise_lines_after=nnoise_after, n_final=len(oi.final),
                n_abs_final=nabs, ideal_recs_on_own_ancilla=bool(ok_anc), n_ideal_recs=len(ideal))


def run_trace(pir, faults, seed, workdir):
    ff = os.path.join(workdir, 'faults_%d.txt' % seed)
    with open(ff, 'w') as f:
        for li, tgt, paulis in faults:
            f.write('%d %d %s\n' % (li, tgt, ' '.join(str(x) for x in paulis)))
    r = subprocess.run([C.PROTOSIM + '/engine/protosim', pir, 'trace', 'faults=' + ff, 'seed=%d' % seed, 'abort=0'],
                       capture_output=True, text=True, timeout=120)
    rec, det, fq = {}, {}, None
    for line in r.stdout.splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == 'REC':
            rec[int(f[1])] = int(f[3].split('=')[1])
        elif f[0] == 'DET':
            det[int(f[1])] = int(f[3].split('=')[1])
        elif f[0] == 'FRAMEQ':
            fq = (np.array([int(c) for c in f[1].split('=')[1]], dtype=np.uint8),
                  np.array([int(c) for c in f[2].split('=')[1]], dtype=np.uint8))
        elif f[0] == 'STATUS':
            status = f[1]
    return rec, det, fq, status


def random_faults(lines, rng, nq=4, nt=2, late_frac=0.6):
    ntick = max(t for _, _, t in lines) + 1
    qi = [i for i, (op, n, t) in enumerate(lines) if op.startswith('Q')]
    ti = [i for i, (op, n, t) in enumerate(lines) if not op.startswith('Q')]
    late = [i for i in qi if lines[i][2] >= 0.75 * ntick]
    out = []
    for k in range(nq):
        pool = late if (rng.random() < late_frac and late) else qi
        li = int(rng.choice(pool))
        op, n, t = lines[li]
        tg = int(rng.integers(n))
        if op == 'QDEP1':
            p = [0, 0]
            while p == [0, 0]:
                p = [int(rng.integers(2)), int(rng.integers(2))]
        elif op == 'QDEP2':
            p = [0, 0, 0, 0]
            while p == [0, 0, 0, 0]:
                p = [int(x) for x in rng.integers(2, size=4)]
        elif op == 'QXERR':
            p = [1, 0]
        else:
            p = [0, 1]
        out.append((li, tg, p))
    for k in range(nt):
        if not ti:
            break
        li = int(rng.choice(ti))
        op, n, t = lines[li]
        tg = int(rng.integers(n))
        if op == 'TDEP1':
            p = [0, 0]
            while p == [0, 0]:
                p = [int(rng.integers(3)), int(rng.integers(3))]
        elif op == 'TDEP2':
            p = [0, 0, 0, 0]
            while p == [0, 0, 0, 0]:
                p = [int(x) for x in rng.integers(3, size=4)]
        elif op == 'HDEP2':
            p = [0, 0, 0, 0]
            while p == [0, 0, 0, 0]:
                p = [int(rng.integers(2)), int(rng.integers(2)), int(rng.integers(3)), int(rng.integers(3))]
        elif op == 'TXERR':
            p = [int(rng.integers(1, 3)), 0]
        else:
            p = [0, int(rng.integers(1, 3))]
        out.append((li, tg, p))
    return out


def check_traces(oi, ntrace, seed0=1):
    lines = noise_lines(oi.pir)
    rng = np.random.default_rng(seed0)
    wd = os.path.join(C.TMP, 'trace')
    os.makedirs(wd, exist_ok=True)
    data = np.array(oi.data_ids)
    nviol = 0
    nchk = 0
    statuses = {}
    nz_last = 0
    for k in range(ntrace):
        faults = random_faults(lines, rng)
        rec, det, fq, st = run_trace(oi.pir, faults, seed0 + k, wd)
        statuses[st] = statuses.get(st, 0) + 1
        fx, fz = fq[0][data], fq[1][data]
        for (typ, a), (did, irec, lrec) in oi.final.items():
            H = oi.HZ if typ == 'Z' else oi.HX
            syn = int((H[a].astype(int) @ (fx if typ == 'Z' else fz).astype(int)) % 2)
            nchk += 1
            if rec[irec] != syn:
                nviol += 1
            last = rec[lrec] if lrec is not None else 0
            nz_last += last
            if last != (det[did] ^ syn):
                nviol += 1
    return dict(ntrace=ntrace, checks=nchk, violations=nviol, statuses=statuses, nonzero_last_records=nz_last)


def check_xchains(oi, sh):
    """C: R_last(X, a) from the chain detectors vs D_final xor synd."""
    D, fx, fz = sh['D'], sh['fx'], sh['fz']
    mZ, mX = oi.m_last(D, fx, fz)
    bad = 0
    nnz = 0
    for a in range(oi.HX.shape[0]):
        ch = oi.chains['X|%d' % a]
        assert ch[0][2] == 'abs', ch[0]
        v = np.zeros(D.shape[0], dtype=np.uint8)
        for did, stage, mode in ch:
            if stage == 'FINAL':
                continue
            assert mode in ('abs', 'diff') and did >= 0, (a, did, stage, mode)
            v ^= D[:, did]
        bad += int((v != mX[:, a]).sum())
        nnz += int(v.sum())
    return dict(shots=int(D.shape[0]), mismatches=bad, nonzero_last_X_records=nnz)


def main():
    name, noise, p = sys.argv[1], sys.argv[2], sys.argv[3]
    ntrace = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    ci = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    pir = C.pir_path(name, noise, p)
    oi = C.OuterInfo(pir)
    res = dict(design=name, noise=noise, p=p)
    res['A_structure'] = check_structure(oi)
    print('A', res['A_structure'], flush=True)
    t0 = time.time()
    res['B_traces'] = check_traces(oi, ntrace)
    print('B', res['B_traces'], '(%.0fs)' % (time.time() - t0), flush=True)
    if ci < 0:
        return
    tag, nt, npz, q = C.chunks(name, noise, p)[ci]
    kind = C.DESIGNS[name][1]
    import passdec
    t0 = time.time()
    jl, tmp = C.plain_jsonl(tag)
    try:
        A, sh = passdec.load_pass(pir, jl, float(q))
    finally:
        if tmp:
            os.remove(jl)
    print('loaded %s: %d records, %d ok (%.0fs)' % (os.path.basename(tag), len(sh['ok']), sh['ok'].sum(),
                                                   time.time() - t0), flush=True)
    res['C_xchains'] = check_xchains(oi, sh)
    print('C', res['C_xchains'], flush=True)
    t0 = time.time()
    r = passdec.production_decode(A, sh, pir, float(q), kind)
    z = np.load(npz)
    from post.decoders import fidelity
    idx = r['idx']
    fx, fz = sh['fx'][idx], sh['fz'][idx]
    a = (fx[:, oi.zbar_pos].sum(axis=1) % 2) ^ r['pX']
    b = (fz[:, oi.xbar_pos].sum(axis=1) % 2) ^ r['pZ']
    F2 = fidelity(sh['psi'][idx], a, b)
    res['D_F_identity'] = dict(chunk=os.path.basename(tag), n_npz=int(len(z['F'])), n_ok=int(len(idx)),
                               max_absdiff_F_rerun_vs_npz=float(np.max(np.abs(r['F'] - z['F']))) if len(idx) else 0.0,
                               max_absdiff_F_formula_vs_npz=float(np.max(np.abs(F2 - z['F']))) if len(idx) else 0.0,
                               max_absdiff_gX=float(np.max(np.abs(r['gX'] - z['gX']))),
                               max_absdiff_gZ=float(np.max(np.abs(r['gZ'] - z['gZ']))),
                               max_absdiff_pwX=float(np.max(np.abs(r['pwX'] - z['pwX']))),
                               max_absdiff_pwZ=float(np.max(np.abs(r['pwZ'] - z['pwZ']))),
                               n_fail_npz=int((1 - z['F'] > 1e-6).sum()), seconds=time.time() - t0)
    print('D', res['D_F_identity'], flush=True)
    os.makedirs(C.G3 + '/val', exist_ok=True)
    with open(C.G3 + '/val/step1_%s_%s_%s.json' % (name, noise, p), 'w') as f:
        json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
