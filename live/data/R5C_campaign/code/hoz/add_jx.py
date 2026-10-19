"""Joint-X rule (agent B_handoff2): the X sector decoded jointly (pass + R_0 + source rounds + cat residuals, from
run_joint.py), the Z sector strict as in the production 'better' rule (D'_X = 0, production pass decode of the Z
sector with a zero final round), the label check kept.  Adds jx_* fields to a run_joint output.

    python add_jx.py <pir> <chunk_stem> <out.npz> <seed> <q> <tables_dir> [--nopass] [--limit N]
The hand-off shots are recomputed with the same seed (deterministic) and checked against the stored record."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def add_jx(res, o, shots, H, pir, p, tdir, sel_only=None):
    import numpy as np
    import jointdec
    from post.decoders import fidelity
    S = len(shots.idx)
    need = np.flatnonzero(o['cat_ok'] & ~o['dp_x'].any(axis=1))
    if sel_only is not None:
        need = np.intersect1d(need, sel_only)
    predZ = np.zeros(S, np.uint8); pwZ = np.full(S, 0.5); wZ = np.full((S, 2), np.inf)
    if len(need):
        import hredecode
        os.environ['HANDOFF_KEEP_TABLES'] = '1'
        lk = os.path.join(tdir, 'lock_prod_' + os.path.basename(pir)[:-4])
        jointdec._lock(lk)
        try:
            import post.slicedec
            if os.environ.get('B_NO_MMAP') != '1':
                post.slicedec.SliceDecoder.tables = jointdec.MSliceDecoder.tables
            R = hredecode.ReDecoder(pir, p)
        finally:
            os.remove(lk)
        newfin = np.zeros((len(need), len(H.HX)), dtype=np.uint8)
        W_, Z_ = R.decode([shots.det[i] for i in need], 'Z', H.fin_x, newfin)
        pr, pw = hredecode.summarize(W_, Z_)
        predZ[need] = pr; pwZ[need] = pw; wZ[need] = W_
    acc0 = np.zeros(S, bool); acc0[need] = True
    a = o['obs'][:, 0] ^ o['predX_t'] ^ res['joint_predX']
    b = o['obs'][:, 1] ^ o['predZ_t'] ^ predZ
    F = fidelity(shots.psi, a, b)
    res['jx_acc0'] = acc0
    res['jx_pwZ'] = pwZ; res['jx_wZ'] = wZ; res['jx_predZ'] = predZ
    res['jx_F'] = np.where(acc0, F, np.nan)
    res['dp_x'] = o['dp_x'].astype(np.uint8)
    return res


def main():
    a = sys.argv[1:]
    pir, stem, out, seed, q, tdir = a[0], a[1], a[2], int(a[3]), float(a[4]), a[5]
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
    os.environ.setdefault('B_PROD_TABLES', tdir); os.environ.setdefault('B_TABLES', tdir)
    import numpy as np
    import hsim, jointdec, run_joint
    z = np.load(out)
    res = {k: z[k] for k in z.files}
    if 'jx_F' in res and '--force' not in a:
        print('has jx', out); return
    p = float(os.path.basename(pir)[:-4].rsplit('_', 1)[1])
    t0 = time.time()
    circ = os.path.join(os.path.dirname(os.path.abspath(out)), 'circ_' + os.path.basename(out)[:-4])
    H = hsim.Handoff(pir, circ, verbose=False)
    if '--nopass' in a:
        from post.softbb import SoftBB
        shots = run_joint.NoPassShots(stem, SoftBB(pir, lam_soft=q), limit=limit)
    else:
        shots = hsim.PassShotsBB(stem, limit=limit)
    o = H.process(shots, seed, decode_all=True)
    assert np.array_equal(o['idx'], res['idx']) and np.array_equal(o['cat_ok'], res['joint_acc0'])
    assert np.array_equal(o['ps_src'], res['ps_src'])
    res = add_jx(res, o, shots, H, pir, p, tdir)
    np.savez(out, **res)
    print('%s: joint-X candidates (label check, D\'_X = 0) %d; %.0fs' % (os.path.basename(out), int(res['jx_acc0'].sum()),
                                                                       time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
