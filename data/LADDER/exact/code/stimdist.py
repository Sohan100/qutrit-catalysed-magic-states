"""LADDER exact: outer circuit distance of the production decoding model (the stim mirror of post/mirror.py, built with
the arguments SoftAnalyzer uses for policy tl2s), with the minimum-weight undetectable logical errors mapped to PIR
noise locations.

    python3 stimdist.py <pir> <q> <out json>
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
os.chdir('@QCAT_ROOT@/root/home/claude/work/protosim')
from post.mirror import build_mirror  # noqa: E402
from pirmap import PirMap  # noqa: E402

pir, q, outp = sys.argv[1], float(sys.argv[2]), sys.argv[3]
M = PirMap(pir)
res = {}
for s in 'XZ':
    kw = dict(cat_z=0.0, reject_windows=('layers' if s == 'X' else None), lam_det=True, window=False, tref='g1',
              lam_soft=q, rej_mode=('mark' if s == 'X' else 'drop'))
    m = build_mirror(pir, s, **kw)
    c = m.circuit
    errs = c.search_for_undetectable_logical_errors(dont_explore_detection_event_sets_with_size_above=4,
                                                     dont_explore_edges_with_degree_above=4,
                                                     dont_explore_edges_increasing_symptom_degree=False,
                                                     canonicalize_circuit_errors=True)
    out = []
    for e in errs:
        loc = e.circuit_error_locations[0]
        pp = [(str(t.gate_target), ) for t in loc.flipped_pauli_product]
        out.append(dict(tick=loc.tick_offset, gate=loc.instruction_targets.gate,
                        targets=[str(t.gate_target) for t in loc.instruction_targets.targets_in_range],
                        paulis=[str(t.gate_target) for t in loc.flipped_pauli_product]))
    res[s] = dict(distance=len(errs), errors=out)
    print(s, 'sector circuit distance', len(errs), flush=True)
    for o in out:
        print('   ', o)
json.dump(res, open(outp, 'w'), indent=1)
