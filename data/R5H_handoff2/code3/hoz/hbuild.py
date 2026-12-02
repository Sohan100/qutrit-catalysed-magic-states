"""Fault tolerant hand-off of the pass output into a 15 x 15 rotated surface code (agent G12), version 2.

    from hbuild import build_handoff
    H = build_handoff('@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir/s2k_SI1000_0.001.pir', out_dir)

Circuit (r = d_eff of the pass: 3 for set 1, 6 for set 2a, 5 for set 2b, see D_EFF):
  R_0        one round of the source Z checks (pass schedule).  Its records are the pass decoder's final Z round.
  j = 1..r   CZ_j from a verified cat (|Zbar_src| + 15 qubits, delivered by an offline factory, hcat.py) onto
             supp(Zbar_src) and the target column, MX of the cat, mu_j = parity.  For j < r, one round R_j of the
             source Z checks and one full round T_j of the target between CZ_j and CZ_{j+1}.
  readout    MX of every source data qubit after CZ_r (xi = parity on supp(Xbar_src)); the X checks recomputed from
             it are the pass decoder's final X round (a readout flip is a data Z error before an ideal round).
  target     data RX at tick 0, first round after CZ_1 (so X errors before CZ_1 act on |+> and are trivial),
             5 noisy rounds after CZ_r, noiseless MPP readout of every check and of Z_R Z_col, X_R X_row.
Detectors: SRC0 (R_0 records alone, the simulator adds m_last), SRCF (recomputed X checks alone, the simulator adds
m_last), SRC (R_j vs R_{j-1}), CAT (mu_j vs mu_{j+1}), TGT (target).  Observables: 0 = Z_R Z_col + mu_1 (X-type
output error), 1 = X_R X_row + xi (Z-type output error).  R is a noiseless reference qubit entangled with the source
logical by the noiseless prefix (hcodes.source_state_prefix).

Three stim circuits share detectors and observables:
  'sim'      cats prepared noiselessly at A_j (the factory frame is injected there by the simulator)
  'model'    cats prepared in line with the factory's noise and no verification (decoder's error model only)
  'noiseless' everything noiseless (validation)
"""
import json, os, re, sys
import numpy as np
import stim
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
PROTOSIM = (os.environ.get('PROTOSIM') or ('@QCAT_ROOT@/root/home/claude/work/protosim' if os.path.isdir('@QCAT_ROOT@/root/home/claude/work/protosim') else os.getcwd()))
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from core.ir import Circuit, NoiseModel  # noqa: E402
from pir2stim_t import pir_to_stim_t  # noqa: E402
import hcodes, hcat  # noqa: E402

ROUNDS_AFTER = 5
# Fault distance of each pass (paper Table 1 and final_v9.tex, code sets): the catalyst's X_L needs d_X faults, 3 for
# the colour code (set 1), 6 for [[19,1,6]]_3 (set 2a), 5 for the 5x3 qutrit surface code (set 2b), min with the outer
# distance 7 (Shor) or 6 (BB).  The hand-off uses r = d_eff repetitions and a cat verified to the same distance.
D_EFF = {'set1_baseline': 3, 's2qj': 6, 's2k': 5}


def pass_noise(pir_pass):
    with open(pir_pass) as f:
        f.readline()
        h = f.readline()
    m = re.match(r'# noise (\S+) p=(\S+) resonator=(\S+) merge_1q=(\d)', h)
    return m.group(1), float(m.group(2)), m.group(3), bool(int(m.group(4)))


def rotated_at_junction(pir_pass, data_ids, xanc_ids):
    """Source data qubits that the pass leaves in the Hadamard frame (SI1000): in the pass PIR their first
    operation in the ideal final round is a CZ with an X-check ancilla without a preceding H, because the compiler
    cancelled the pass's last H against that round's first H.  The hand-off starts with Z-check CZs (data as
    control, no H), so in the composed circuit that last H of the pass is executed: one-qubit gate noise p/10."""
    lines = open(pir_pass).read().split('\n')
    start = None
    for i, l in enumerate(lines):
        if l.startswith('QLINK_FINAL'):
            start = i
    if start is None:
        return []
    i = start
    while not lines[i].startswith('TICK'):
        i += 1
    seen = set(); rot = []
    dset = set(data_ids); xset = set(xanc_ids)
    for l in lines[i + 1:]:
        f = l.split()
        if not f:
            continue
        if f[0] in ('CZ', 'CX'):
            tg = [int(x) for x in f[1:]]
            for a, b in zip(tg[0::2], tg[1::2]):
                for q, other in ((a, b), (b, a)):
                    if q in dset and q not in seen:
                        seen.add(q)
                        if f[0] == 'CZ' and other in xset:
                            rot.append(q)
        elif f[0] in ('H', 'R', 'RX', 'M', 'MX', 'X', 'Z'):
            for x in f[1:]:
                q = int(x)
                if q in dset:
                    seen.add(q)
    return sorted(rot)


def cat_circuit(ckey, noise, p, merge, resmode, path, verify=True):
    """Stim circuit of one cat on qubits 0..N-1 (chain order); with verify, the check ancillas are N..N+V-1,
    measured one tick after the last verification CX (the cat waits for the result), one VER detector each."""
    cd = hcat.DESIGNS[ckey]
    N = cd['N']
    c = Circuit()
    cat = [c.qubit('c%d' % i) for i in range(N)]
    anc = [c.qubit('v%d' % k) for k in range(len(cd['checks']))] if verify else []
    S = len(hcat.chain_steps(N, cd['root'])); V = len(hcat.verify_schedule(cd['checks']))
    if verify:
        t_ready = 1 + S + V
        recs = hcat.emit_cat(c, ckey, cat, anc, 0, t_ready, 0, t_ready)
        for rec in recs:
            c.detector([(1, rec)], kind='Q', tags=('VER',))
        c.op(t_ready + 1, 'I', cat, noiseless=True)      # live through the measurement tick
    else:
        # chain only (decoder model): same CX ticks
        c.op(0, 'R', [cat[i] for i in range(N) if i != cd['root']])
        c.op(0, 'RX', [cat[cd['root']]])
        for s, st in enumerate(hcat.chain_steps(N, cd['root'])):
            c.op(1 + s, 'CX', [x for (a, b) in st for x in (cat[a], cat[b])])
        c.op(1 + S, 'I', cat, noiseless=True)
    c.write(path, NoiseModel(noise, p, resonator=resmode, merge_1q=merge))
    circ, tags, ids, _ = pir_to_stim_t(path)
    return circ


def ghz_noiseless(ckey, qubits):
    cd = hcat.DESIGNS[ckey]
    c = stim.Circuit()
    root = cd['root']
    c.append('R', [qubits[i] for i in range(cd['N'])])
    c.append('H', [qubits[root]])
    for st in hcat.chain_steps(cd['N'], root):
        c.append('CX', [x for (a, b) in st for x in (qubits[a], qubits[b])])
    return c


def remap(circ, qmap):
    out = stim.Circuit()
    for inst in circ:
        tg = []
        for t in inst.targets_copy():
            if t.is_qubit_target:
                tg.append(qmap[t.value])
            else:
                tg.append(t)
        out.append(inst.name, tg, inst.gate_args_copy())
    return out


def build_handoff(pir_pass, out_dir, r=None, D=15, rounds_after=ROUNDS_AFTER, tag=None):
    os.makedirs(out_dir, exist_ok=True)
    noise, p, resmode, merge = pass_noise(pir_pass)
    src = hcodes.source_code(pir_pass)
    fam = src['family']
    dname = os.path.basename(pir_pass)[:-4].rsplit('_', 2)[0]
    d_eff = D_EFF.get(dname, src['dpass'])
    # r = d_eff by default; HANDOFF_R overrides it for comparison runs.  The cat is verified to d_eff either way.
    r = r or int(os.environ.get('HANDOFF_R', '0') or 0) or d_eff
    ckey = ('bb' if fam == 'bb' else 'shor') + str(d_eff)
    cd = hcat.DESIGNS[ckey]
    tgt = hcodes.target_code(D)
    n = src['n']
    HX = np.array(src['HX'], dtype=np.uint8); HZ = np.array(src['HZ'], dtype=np.uint8)
    THX = np.array(tgt['HX'], dtype=np.uint8); THZ = np.array(tgt['HZ'], dtype=np.uint8)
    zs = src['sched']['Z']
    # agent R2K: global relabelling of the 8 CX slots of the source Z rounds (hand-off only).  sigma[s-1] + 1 is the
    # new slot of old slot s.  Default: the relabelling that removes every Z-path logical of <= 4 faults (hooks of
    # the Z-check ancillas plus final-window faults, R2K hookdist.py); HANDOFF_ZSIGMA=none keeps the pass schedule.
    _sg = os.environ.get('HANDOFF_ZSIGMA', '0,1,2,6,3,7,4,5')
    if _sg and _sg != 'none':
        _sg = [int(x) for x in _sg.split(',')]
        assert sorted(_sg) == list(range(len(_sg)))
        zs = [[(_sg[s - 1] + 1, q) for s, q in lst] for lst in zs]
    nsl = max(s for lst in zs for s, _ in lst)
    P = max(nsl, 4) + 2

    c = Circuit()
    sd = [c.qubit('s_d%d' % i) for i in range(n)]
    sz = [c.qubit('s_z%d' % a) for a in range(len(HZ))]
    td = [c.qubit('t_d%d' % i) for i in range(tgt['n'])]
    tz = [c.qubit('t_z%d' % a) for a in range(len(THZ))]
    tx = [c.qubit('t_x%d' % a) for a in range(len(THX))]
    cq = [c.qubit('cat%d' % i) for i in range(cd['N'])]
    # agent R5H: HANDOFF_UC=1 reads each cat by uncomputing it to a GHZ pair (4 CX ticks of a fan-in tree after the
    # CZ) and MX of the pair at the next measurement tick of the source and target rounds; two cat registers alternate
    # so that cat j is read while cat j+1 is coupled.  The other cat qubits are read by M (records not used).
    UC = os.environ.get('HANDOFF_UC', '0') == '1'
    cq2 = [c.qubit('catb%d' % i) for i in range(cd['N'])] if UC else cq
    nq_ir = c.nq
    RQ = nq_ir

    col = tgt['column']
    srcpos = cd['src_pos']
    partner = []; si = ti = 0
    for i in range(cd['N']):
        if i in srcpos:
            partner.append(sd[src['zbar_pos'][si]]); si += 1
        else:
            partner.append(td[col[ti]]); ti += 1
    assert si == len(src['zbar_pos']) and ti == D

    A = {1: nsl + 1}
    for j in range(2, r + 1):
        A[j] = A[j - 1] + P
    B = {j: A[j] + 1 for j in A}

    zchk = [(sz[a], [(s, sd[q]) for s, q in zs[a]]) for a in range(len(HZ))]
    tsched = tgt['sched']['full']
    tzchk = [(tz[a], [(s, td[q]) for s, q in tsched['Z'][a]]) for a in range(len(THZ))]
    txchk = [(tx[a], [(s, td[q]) for s, q in tsched['X'][a]]) for a in range(len(THX))]

    def emit(chk_z, chk_x, t_reset, slot0, t_meas):
        za = [a for a, _ in chk_z]; xa = [a for a, _ in chk_x]
        if za:
            c.op(t_reset, 'R', za)
        if xa:
            c.op(t_reset, 'RX', xa)
        ns = max([s for _, lst in chk_z for s, _ in lst] + [s for _, lst in chk_x for s, _ in lst])
        for s in range(1, ns + 1):
            pairs = []
            for a, lst in chk_z:
                pairs += [x for ss, q in lst if ss == s for x in (q, a)]
            for a, lst in chk_x:
                pairs += [x for ss, q in lst if ss == s for x in (a, q)]
            if pairs:
                c.op(slot0 + s - 1, 'CX', pairs)
        zr = list(c.op(t_meas, 'M', za)) if za else []
        xr = list(c.op(t_meas, 'MX', xa)) if xa else []
        return zr, xr

    c.alloc(0, qubits=sd)
    c.op(0, 'RX', td)
    dets = []
    def det(terms, *tags):
        dets.append(([(1, x) for x in terms], tags))
    zr, _ = emit(zchk, [], 0, 1, A[1])
    for a, rec in enumerate(zr):
        det([rec], 'SRC0', 'Z%d' % a)
    last_sz = zr
    last_tz = last_tx = None
    mus = []
    cq_reps = []
    for j in range(1, r + 1):
        rg = cq if (j % 2 == 1 or not UC) else cq2
        cq_reps.append(rg)
        c.alloc(A[j], qubits=rg)
        c.op(A[j], 'CZ', [x for i in range(cd['N']) for x in (rg[i], partner[i])])
        if UC:
            # fan-in CX(keeper -> leaver) of the cat in its X frame down to a GHZ pair, on ticks that already hold
            # one-qubit sub-ticks under SI1000 (B_j and the target round's CX ticks), then H on the pair one tick
            # before the shared measurement tick and M there: no extra layer in which the data idle
            tm = A[j + 1] if j < r else B[r] + 5
            fan = [B[j], A[j] + 6, A[j] + 7, A[j] + 8] if j < r else [B[r], B[r] + 1, B[r] + 2, B[r] + 3]
            act = list(range(cd['N'])); k_ = 0
            while len(act) > 2:
                prs = [(act[k], act[k + 1]) for k in range(0, len(act) - 1, 2)]
                keep = [act[k] for k in range(0, len(act) - 1, 2)] + ([act[-1]] if len(act) % 2 else [])
                c.op(fan[k_], 'CX', [x for (a_, b_) in prs for x in (rg[a_], rg[b_])])
                k_ += 1; act = keep
            assert fan[k_ - 1] < tm - 1
            c.op(tm - 1, 'H', [rg[i] for i in act])
            mus.append(list(c.op(tm, 'M', [rg[i] for i in act])))
            c.op(tm, 'M', [rg[i] for i in range(cd['N']) if i not in act])
        else:
            mus.append(list(c.op(B[j], 'MX', cq)))
        if j > 1:
            det(mus[-2] + mus[-1], 'CAT', 'J%d' % j)
        if j < r:
            zr, _ = emit(zchk, [], B[j], A[j + 1] - nsl, A[j + 1])
            for a, rec in enumerate(zr):
                det([rec, last_sz[a]], 'SRC', 'Z%d' % a)
            last_sz = zr
            tzr, txr = emit(tzchk, txchk, B[j], A[j + 1] - 4, A[j + 1])
            for a, rec in enumerate(txr):
                det([rec] + ([last_tx[a]] if last_tx else []), 'TGT', 'X')
            if last_tz:
                for a, rec in enumerate(tzr):
                    det([rec, last_tz[a]], 'TGT', 'Z')
            last_tz, last_tx = tzr, txr
    smx = list(c.op(B[r], 'MX', sd))
    for a in range(len(HX)):
        det([smx[q] for q in np.flatnonzero(HX[a])], 'SRCF', 'X%d' % a)
    xi_recs = [smx[q] for q in src['xbar_pos']]
    t = B[r]
    for kk in range(rounds_after):
        tzr, txr = emit(tzchk, txchk, t, t + 1, t + 5)
        for a, rec in enumerate(txr):
            det([rec] + ([last_tx[a]] if last_tx else []), 'TGT', 'X')
        if last_tz:
            for a, rec in enumerate(tzr):
                det([rec, last_tz[a]], 'TGT', 'Z')
        last_tz, last_tx = tzr, txr
        t += 6
    t_end = t
    c.op(t_end, 'I', td, noiseless=True)
    for terms, tags in dets:
        c.detector(terms, kind='Q', tags=tags)
    stem = tag or os.path.basename(pir_pass)[:-4]
    out = {}
    nm = {'noisy': NoiseModel(noise, p, resonator=resmode, merge_1q=merge),
          'noiseless': NoiseModel(noise, 0.0, resonator=resmode, merge_1q=merge)}
    rot = rotated_at_junction(pir_pass, list(range(n)), src['outer_json']['xanc_ids']) if noise == 'SI1000' else []
    prefix = hcodes.source_state_prefix(src, sd, RQ)
    # cat circuits (chain order qubit 0..N-1 -> cq)
    cat_f = cat_circuit(ckey, noise, p, merge, resmode, os.path.join(out_dir, stem + '.catfactory.pir'), verify=True)
    cat_m = cat_circuit(ckey, noise, p, merge, resmode, os.path.join(out_dir, stem + '.catmodel.pir'), verify=False)
    qmaps = [{i: rg[i] for i in range(cd['N'])} for rg in cq_reps]
    ghzs = [ghz_noiseless(ckey, rg) for rg in cq_reps]
    for kind in ('noisy', 'noiseless'):
        pir_out = os.path.join(out_dir, '%s.handoff.%s.pir' % (stem, kind))
        c.write(pir_out, nm[kind])
        main, det_tags, det_ids, tick_at = pir_to_stim_t(pir_out)
        splits = [tick_at[A[j]] for j in range(1, r + 1)]
        segs = []
        prev = 0
        for sidx in splits:
            segs.append(main[prev:sidx]); prev = sidx
        segs.append(main[prev:])
        junction = stim.Circuit()
        if kind == 'noisy' and rot:
            junction.append('DEPOLARIZE1', [sd[q] for q in rot], p / 10)
        variants = {}
        for var in (('sim', 'model') if kind == 'noisy' else ('noiseless',)):
            full = stim.Circuit()
            full += prefix
            npre = len(full)
            full += junction
            seg_starts = []
            for j in range(r + 1):
                if j > 0:
                    if var == 'model':
                        full += remap(cat_m, qmaps[j - 1])
                    else:
                        full += ghzs[j - 1]
                    seg_starts.append(len(full))
                full += segs[j]
            variants[var] = (full, npre, seg_starts)
        out[kind] = dict(variants=variants, det_tags=det_tags, det_ids=det_ids, pir=pir_out,
                         meta=json.load(open(pir_out[:-4] + '.meta.json')))
    # ---- ideal readout appended to every variant
    nrec_main = None
    def append_readout(full):
        cur = full.num_measurements
        mpp_x = []; mpp_z = []
        for a in range(len(THX)):
            tg = []
            for q in np.flatnonzero(THX[a]):
                tg += [stim.target_x(td[q]), stim.target_combiner()]
            full.append('MPP', tg[:-1]); mpp_x.append(cur); cur += 1
        for a in range(len(THZ)):
            tg = []
            for q in np.flatnonzero(THZ[a]):
                tg += [stim.target_z(td[q]), stim.target_combiner()]
            full.append('MPP', tg[:-1]); mpp_z.append(cur); cur += 1
        tg = [stim.target_z(RQ)]
        for q in col:
            tg += [stim.target_combiner(), stim.target_z(td[q])]
        full.append('MPP', tg); oz = cur; cur += 1
        xrow = [q for q in range(tgt['n']) if tgt['xL'][q]]
        tg = [stim.target_x(RQ)]
        for q in xrow:
            tg += [stim.target_combiner(), stim.target_x(td[q])]
        full.append('MPP', tg); ox = cur; cur += 1
        rel = lambda i: stim.target_rec(i - cur)
        for a in range(len(THX)):
            full.append('DETECTOR', [rel(mpp_x[a]), rel(last_tx[a].index)])
        for a in range(len(THZ)):
            full.append('DETECTOR', [rel(mpp_z[a]), rel(last_tz[a].index)])
        full.append('OBSERVABLE_INCLUDE', [rel(oz)] + [rel(x.index) for x in mus[0]], 0)
        full.append('OBSERVABLE_INCLUDE', [rel(ox)] + [rel(x.index) for x in xi_recs], 1)
        # agent R4H: gauge observables 2..k = Xbar_2..Xbar_k of the source from the destructive MX readout.  Logical
        # qubits 2..k of bb42 are in |+>_L at the end of the pass (engine spec 4.1, 4.5; source_state_prefix), so these
        # parities are deterministic: 5 extra X-type checks of the Z sector.  HANDOFF_GAUGE=0 leaves them out.
        if os.environ.get('HANDOFF_GAUGE', '1') == '1' and fam == 'bb':
            XLg = np.array(src['Xlog'], dtype=np.uint8)
            for jg in range(1, XLg.shape[0]):
                full.append('OBSERVABLE_INCLUDE', [rel(smx[qq].index) for qq in np.flatnonzero(XLg[jg])], 1 + jg)
        return xrow
    for kind in out:
        for var, (full, npre, ss) in out[kind]['variants'].items():
            xrow = append_readout(full)
    det_tags = out['noisy']['det_tags']
    assert det_tags == out['noiseless']['det_tags']
    cls = []; sector = []; src0 = []; srcf = []
    for k, tg_ in enumerate(det_tags):
        kind = tg_[0]
        cls.append(kind)
        sector.append(tg_[1][0] if kind == 'TGT' else '-')
        if kind == 'SRC0':
            src0.append((k, 'Z', int(tg_[1][1:])))
        if kind == 'SRCF':
            srcf.append((k, 'X', int(tg_[1][1:])))
    for a in range(len(THX)):
        cls.append('TGT'); sector.append('X')
    for a in range(len(THZ)):
        cls.append('TGT'); sector.append('Z')
    wm = out['noisy']['meta']
    live = wm['live_counts']
    fac = out['noisy']['variants']  # placeholder to keep the structure explicit
    catf_meta = json.load(open(os.path.join(out_dir, stem + '.catfactory.meta.json')))
    meta = dict(pir_pass=pir_pass, noise=noise, p=p, family=fam, r=r, d_eff=d_eff, cat_key=ckey, D=D,
                rounds_after=rounds_after, period=P,
                n_src=n, nqubits_ir=nq_ir, RQ=RQ, sd=sd, cq=cq, cq_reps=cq_reps, uc=UC,
                det_ids=[int(x) for x in out['noisy']['det_ids']], ticks_orig=t_end + 1, subticks=wm['ntick'],
                qubit_ticks=int(sum(q for q, _ in live)), peak_qubits=int(max(q for q, _ in live)),
                factory=dict(qubits=catf_meta['nqubits'], subticks=catf_meta['ntick'],
                             qubit_ticks=int(sum(q for q, _ in catf_meta['live_counts']))),
                cat_design=dict(key=ckey, N=cd['N'], src_pos=srcpos, checks=cd['checks'], root=cd['root']),
                A=A, rotated_pending_h=rot, det_class=cls, det_sector=sector, src0=src0, srcf=srcf,
                zbar_pos=src['zbar_pos'], xbar_pos=src['xbar_pos'], target_col=col, target_xrow=xrow,
                pir=out['noisy']['pir'])
    json.dump(meta, open(os.path.join(out_dir, stem + '.hmeta.json'), 'w'),
              default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    return dict(sim=out['noisy']['variants']['sim'], model=out['noisy']['variants']['model'],
                noiseless=out['noiseless']['variants']['noiseless'], cat_factory=cat_f, meta=meta, src=src, tgt=tgt)


if __name__ == '__main__':
    H = build_handoff(sys.argv[1], sys.argv[2])
    m = H['meta']
    for v in ('sim', 'model', 'noiseless'):
        c = H[v][0]
        print('%-9s qubits %d, measurements %d, detectors %d, observables %d' % (
            v, c.num_qubits, c.num_measurements, c.num_detectors, c.num_observables))
    print('ticks %d (sub-ticks %d), period %d, peak qubits %d, qubit-ticks %d; factory: %s' % (
        m['ticks_orig'], m['subticks'], m['period'], m['peak_qubits'], m['qubit_ticks'], m['factory']))
    from collections import Counter
    print(Counter(m['det_class']))
    print('pending H at the junction:', m['rotated_pending_h'])
    for v in ('sim', 'model', 'noiseless'):
        dem = H[v][0].detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        print('DEM %s ok: %d errors' % (v, dem.num_errors))
