"""Validation (b) of the hand-off (agent G12): exhaustive single-fault test.

Every single fault of the hand-off is one mechanism of stim's detector error model of the 'sim' circuit
(decompose_errors=False: every Pauli of every noise channel, faults with identical symptoms merged).  Every single
fault inside a cat factory is one mechanism of the factory circuit's model with noiseless MPP observables for the
delivered cat's bit-flip pattern (Z_0 Z_i) and phase (X^N); the faults that pass the verification are injected into
the noiseless hand-off at each repetition.  A fault passes if it is
  rejected: it fires a post-selected detector of the rule, or its cat parities differ from the target decoder's
            crossing labels (better) or either is nonzero (simple), or
  corrected: the decoders' prediction equals its effect on both observables.  Target part: the matching decoder
            (hdecode.py).  Pass part (rule 'better', SRC0/SRCF bits = the pass decoder's final round): the production
            BB decoder (hredecode.py) on an otherwise fault-free pass record; set 1 (strict pass) rejects.
    python3 val_single.py <pir> [rule ...]"""
import os, sys, collections
import numpy as np
import stim
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hbuild, hdecode, hcat, hsim


def main():
    pir = sys.argv[1]
    rules = sys.argv[2:] or ['simple', 'better']
    H = hsim.Handoff(pir, os.environ.get('HANDOFF_CIRC', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/circ'), verbose=False)
    m = H.meta; fam = m['family']
    cls = H.cls
    ndet = len(cls)
    isPS = (cls == 'SRC') | (cls == 'CAT'); is0 = (cls == 'SRC0') | (cls == 'SRCF')
    dem = H.sim_c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    mech = []
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        ds = [t.val for t in inst.targets_copy() if t.is_relative_detector_id()]
        ob = [t.val for t in inst.targets_copy() if t.is_logical_observable_id()]
        mech.append((tuple(ds), tuple(ob)))
    # cat factory mechanisms -> injected frames
    fac = H.catf.copy()
    N = H.N
    for i in range(1, N):
        fac.append('MPP', [stim.target_z(0), stim.target_combiner(), stim.target_z(i)])
        fac.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], i - 1)
    tg = []
    for i in range(N):
        tg += [stim.target_x(i), stim.target_combiner()]
    fac.append('MPP', tg[:-1]); fac.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], N - 1)
    fdem = fac.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    fmech = set()
    for inst in fdem.flattened():
        if inst.type != 'error':
            continue
        ds = [t.val for t in inst.targets_copy() if t.is_relative_detector_id()]
        if ds:
            continue            # verification fired: the factory discards the cat
        ob = tuple(sorted(t.val for t in inst.targets_copy() if t.is_logical_observable_id()))
        if ob:
            fmech.add(ob)
    # simulate the injected cat faults in the noiseless hand-off (one shot per fault and repetition)
    cat_rows = []
    circ, npre, seg = H.noiseless_c, H.npre_n, H.seg_n
    for j in range(H.r):
        for ob in sorted(fmech):
            xs = np.zeros(N, bool); z0 = False
            for o in ob:
                if o < N - 1:
                    xs[o + 1] = True
                else:
                    z0 = True
            sim = stim.FlipSimulator(batch_size=1, num_qubits=H.nq, seed=3, disable_stabilizer_randomization=True)
            sim.do(circ[:npre]); cur = npre
            for jj, s in enumerate(seg):
                sim.do(circ[cur:s]); cur = s
                if jj == j:
                    for i in range(N):
                        if xs[i]:
                            sim.broadcast_pauli_errors(pauli='X', mask=np.eye(H.nq, 1, -int(H.cq[i]), dtype=bool))
                    if z0:
                        sim.broadcast_pauli_errors(pauli='Z', mask=np.eye(H.nq, 1, -int(H.cq[0]), dtype=bool))
            sim.do(circ[cur:])
            d = np.flatnonzero(sim.get_detector_flips()[:, 0]); o = np.flatnonzero(sim.get_observable_flips()[:, 0])
            cat_rows.append((tuple(d.tolist()), tuple(o.tolist())))
    print('%s: %d hand-off fault classes, %d delivered-cat fault classes x %d repetitions' % (
        os.path.basename(pir), len(mech), len(fmech), H.r), flush=True)
    allm = [('handoff', d, o) for d, o in mech] + [('cat', d, o) for d, o in cat_rows]
    # target decoding of every fault's detector vector
    D = np.zeros((len(allm), ndet), dtype=np.uint8)
    O = np.zeros((len(allm), 2), dtype=np.uint8)
    for k, (_, d, o) in enumerate(allm):
        D[k, list(d)] = 1
        for x in o:
            O[k, x] = 1
    pXt, _, labs = H.dec.decode(D, 'Z'); pZt, _, _ = H.dec.decode(D, 'X')
    catobs = D[:, H.i_cat]
    rej_src = D[:, cls == 'SRC'].any(axis=1)
    rej_cat_simple = catobs.any(axis=1) | labs.any(axis=1)
    rej_cat_better = (labs != catobs).any(axis=1)
    rej_ps = rej_src | rej_cat_simple
    touches0 = D[:, is0].any(axis=1)
    # pass decoder on the SRC0/SRCF part
    pXp = np.zeros(len(allm), np.uint8); pZp = np.zeros(len(allm), np.uint8)
    need = np.flatnonzero(~(rej_src | rej_cat_better) & touches0)
    if 'better' in rules and len(need) and fam == 'bb':
        import hredecode
        R = hredecode.ReDecoder(pir, m['p'])
        nz = len(H.HZ); nx = len(H.HX)
        newz = np.zeros((len(need), nz), np.uint8); newx = np.zeros((len(need), nx), np.uint8)
        newz[:, H.c_src0] = D[need][:, H.i_src0]; newx[:, H.c_srcf] = D[need][:, H.i_srcf]
        W, Z = R.decode([[] for _ in need], 'X', H.fin_z, newz); pXp[need] = hredecode.summarize(W, Z)[0]
        W, Z = R.decode([[] for _ in need], 'Z', H.fin_x, newx); pZp[need] = hredecode.summarize(W, Z)[0]
    touchesF = D[:, cls == 'SRCF'].any(axis=1)
    for rule in rules:
        if rule == 'simple':
            rej = rej_src | rej_cat_simple | touches0
        else:
            rej = rej_src | rej_cat_better | (touches0 if fam == 'shor' else touchesF)
        corr = ((O[:, 0] ^ pXt ^ pXp) == 0) & ((O[:, 1] ^ pZt ^ pZp) == 0)
        bad = np.flatnonzero(~rej & ~corr)
        kinds = collections.Counter(allm[k][0] for k in range(len(allm)))
        print('rule %-6s: rejected %d, corrected %d (target only %d, through the pass decoder %d), FAILED %d' % (
            rule, rej.sum(), (~rej & corr).sum(), (~rej & corr & ~touches0).sum(), (~rej & corr & touches0).sum(),
            len(bad)), flush=True)
        for k in bad[:10]:
            print('   failing fault: %s dets %s obs %s' % (allm[k][0], [(int(x), cls[x]) for x in allm[k][1]][:8],
                                                            allm[k][2]))


if __name__ == '__main__':
    main()
