"""Noise for the BB baseline: protosim's own SD6 / SI1000 compile, applied to the ideal circuit of bbcircuit.py.

We do not reimplement the noise.  build_ir() makes a protosim core.ir.Circuit, Circuit.write() runs protosim's
validation, SI1000 compiler (CX -> H CZ H, RX -> R H, MX -> H M, H-H cancellation, empty sub-ticks deleted),
liveness and noise passes, and post/pir2stim.py turns the PIR into a stim circuit.  NoiseModel defaults are used
(resonator='module', merge_1q=False).  For a qubit-only circuit the module-local resonator rule equals the global
one.  The rates protosim applies (core/ir.py gate_noise and _emit_ops_and_noise, spec section 3):

  SD6(p):    CX/CZ -> DEPOLARIZE2(p) after.  H/X/Z/I -> DEPOLARIZE1(p) after.  Idle live qubit -> DEPOLARIZE1(p).
             R -> X_ERROR(p) after, RX -> Z_ERROR(p) after, M -> X_ERROR(p) before, MX -> Z_ERROR(p) before.
  SI1000(p): CZ -> DEPOLARIZE2(p).  H -> DEPOLARIZE1(p/10).  Idle -> DEPOLARIZE1(p/10).  R -> X_ERROR(2p) after.
             M -> X_ERROR(5p) before.  Idle qubit in a (sub-)tick holding any noisy R or M -> extra DEPOLARIZE1(2p).
  Liveness: a qubit is live from its first op to its last op; between a measurement and a later reset it is dead
  (no idle noise), so ancillas measured in one tick and reset in the next never idle.

census(circuit) lists every noise channel and rate in a compiled stim circuit (used in REPORT.md).
"""
import sys
sys.dont_write_bytecode = True
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from core.ir import NoiseModel  # noqa: E402
from post.pir2stim import pir_to_stim  # noqa: E402
sys.path.insert(0, HERE)
import bbcircuit  # noqa: E402

PIRDIR = os.path.join(HERE, 'pir')


def compile_circuit(n, rounds, model='SD6', p=1e-3, x_dets=True, keep_pir=False, basis='Z'):
    """Return (stim.Circuit, det_tags, info) for the n-qubit BB code, memory in `basis`, `rounds` cycles.
    x_dets: also add the other type's detectors (statistics only)."""
    c, info = bbcircuit.build_ir(n, rounds, basis=basis, other_dets=x_dets)
    os.makedirs(PIRDIR, exist_ok=True)
    stem = 'bb%d_r%d_%s_%s_%g%s_%d' % (n, rounds, basis, model, p, '' if x_dets else '_main', os.getpid())
    path = os.path.join(PIRDIR, stem + '.pir')
    nm = NoiseModel(model, p) if model != 'NONE' else NoiseModel('NONE')
    c.write(path, nm)
    st, tags = pir_to_stim(path)
    if not keep_pir:
        for ext in ('.pir', '.meta.json'):
            try:
                os.remove(os.path.join(PIRDIR, stem + ext))
            except OSError:
                pass
    info.update(model=model, p=p)
    return st, tags, info


def census(st):
    """Counter {(channel, rate): number of single-qubit (or pair) applications} over the flattened circuit,
    plus gate counts."""
    noise, gates = Counter(), Counter()
    for inst in st.flattened():
        name = inst.name
        if name in ('DETECTOR', 'OBSERVABLE_INCLUDE', 'TICK', 'QUBIT_COORDS', 'SHIFT_COORDS'):
            if name == 'TICK':
                gates['TICK'] += 1
            continue
        ntg = len(inst.targets_copy())
        args = inst.gate_args_copy()
        if args:
            k = 2 if name == 'DEPOLARIZE2' else 1
            noise[(name, round(args[0], 12))] += ntg // k
        else:
            k = 2 if name in ('CX', 'CZ') else 1
            gates[name] += ntg // k
    return noise, gates
