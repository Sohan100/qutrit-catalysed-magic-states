"""Validation (a) of the hand-off (agent G12): with all noise off, the hand-off maps the source logical state onto
the surface code exactly, including the Pauli frame.

The noiseless circuit runs in stim.TableauSimulator (true state evolution with random measurement outcomes).  The
source starts in its code state with logical qubit 1 in a Bell pair with the reference R; a random Pauli frame
(fx, fz) is applied to the source data.  At the end, before the ideal readout, we apply the classical frame update
of the protocol, Xbar_surf^mu_1 Zbar_surf^xi (Xbar = X on the target row, Zbar = Z on the target column), and the
pass decoder's logical correction for the injected frame, Xbar^(zbar.fx) Zbar^(xbar.fz).  If the hand-off transfers
the logical qubit, R and the target logical form the same Bell pair: <Z_R Zbar> = <X_R Xbar> = +1 (hence
<Y_R Ybar> = -1), and every target check is a stabilizer.  Since the Bell pair is transferred, every input state
psi is (channel-state duality).  We also check the detectors: SRC0 = synd_Z(fx), SRCF = synd_X(fz), all others 0.
    python3 val_transfer.py <pir> <trials>"""
import os, sys
import numpy as np
import stim
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hbuild


def main():
    pir, ntr = sys.argv[1], int(sys.argv[2])
    H = hbuild.build_handoff(pir, os.environ.get('HANDOFF_CIRC', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/circ'))
    full, npre, seg = H['noiseless']
    m = H['meta']; src = H['src']; tgt = H['tgt']
    sd = m['sd']; RQ = m['RQ']
    n = src['n']
    HZ = np.array(src['HZ'], dtype=np.uint8); HX = np.array(src['HX'], dtype=np.uint8)
    THX = np.array(tgt['HX'], dtype=np.uint8); THZ = np.array(tgt['HZ'], dtype=np.uint8)
    td = list(range(m['sd'][-1] + 1 + len(HZ), m['sd'][-1] + 1 + len(HZ) + tgt['n']))
    col = m['target_col']; xrow = m['target_xrow']
    # split off the final MPP readout: everything after the last TICK of the main part
    idx_mpp = None
    for i, inst in enumerate(full):
        if inst.name == 'MPP':
            idx_mpp = i
            break
    body = full[:idx_mpp]
    m2d = full.compile_m2d_converter()
    cls = np.array(m['det_class'])
    i_src0 = np.array([k for k, _, _ in m['src0']]); c_src0 = np.array([a for _, _, a in m['src0']])
    i_srcf = np.array([k for k, _, _ in m['srcf']]); c_srcf = np.array([a for _, _, a in m['srcf']])
    rng = np.random.default_rng(5)
    nbad = 0
    for trial in range(ntr):
        fx = (rng.random(n) < 0.15).astype(np.uint8); fz = (rng.random(n) < 0.15).astype(np.uint8)
        if trial == 0:
            fx[:] = 0; fz[:] = 0
        s = stim.TableauSimulator(seed=trial + 11)
        s.do(full[:npre])
        for q in range(n):
            if fx[q]:
                s.x(sd[q])
            if fz[q]:
                s.z(sd[q])
        s.do(full[npre:idx_mpp])
        meas = list(s.current_measurement_record())
        # protocol frame update and logical correction of the injected frame
        mu1 = None; xi = None
        # mu_1 and xi from the observable definitions: obs0 = MPP(Z_R Zcol) + mu_1, obs1 = MPP(X_R Xrow) + xi
        a = int(fx[src['zbar_pos']].sum() % 2); b = int(fz[src['xbar_pos']].sum() % 2)
        # measure the tail on a copy to read mu_1, xi through the converter
        s2 = s.copy()
        s2.do(full[idx_mpp:])
        rec = np.array(s2.current_measurement_record(), dtype=bool)
        dets, obs = m2d.convert(measurements=rec[None, :], separate_observables=True)
        dets = dets[0]; obs = obs[0]
        # expected detectors
        exp = np.zeros(len(cls), dtype=bool)
        exp[i_src0] = ((HZ.astype(int) @ fx) % 2)[c_src0].astype(bool)
        exp[i_srcf] = ((HX.astype(int) @ fz) % 2)[c_srcf].astype(bool)
        okd = np.array_equal(dets, exp)
        oko = (int(obs[0]) == a) and (int(obs[1]) == b)
        # state check: mu_1 and xi from the record (obs bits minus the MPP outcomes)
        mpp_n = len(THX) + len(THZ) + 2
        r_zc = rec[-2]; r_xr = rec[-1]
        mu1 = int(obs[0]) ^ int(r_zc); xi = int(obs[1]) ^ int(r_xr)
        # apply X^mu1 Z^xi (protocol) and X^a Z^b (pass decoder correction of the injected frame) to the target
        if mu1 ^ a:
            for q in xrow:
                s.x(td[q])
        if xi ^ b:
            for q in col:
                s.z(td[q])
        zz = stim.PauliString(s.num_qubits); xx = stim.PauliString(s.num_qubits)
        zz[RQ] = 'Z'; xx[RQ] = 'X'
        for q in col:
            zz[td[q]] = 'Z'
        for q in xrow:
            xx[td[q]] = 'X'
        ez = s.peek_observable_expectation(zz); ex = s.peek_observable_expectation(xx)
        stab_ok = True
        for rows, P in ((THX, 'X'), (THZ, 'Z')):
            for row in rows:
                ps = stim.PauliString(s.num_qubits)
                for q in np.flatnonzero(row):
                    ps[td[q]] = P
                if s.peek_observable_expectation(ps) == 0:
                    stab_ok = False
        ok = okd and oko and ez == 1 and ex == 1 and stab_ok
        nbad += not ok
        if not ok or trial < 3:
            print('trial %d: |fx| %d |fz| %d -> obs (%d,%d) expected (%d,%d), detectors ok %s, <Z_R Zbar> %+d '
                  '<X_R Xbar> %+d, target checks stabilizers %s' % (trial, fx.sum(), fz.sum(), obs[0], obs[1], a, b,
                                                                      okd, ez, ex, stab_ok))
    print('%s: %d trials, %d failures' % (os.path.basename(pir), ntr, nbad))


if __name__ == '__main__':
    main()
