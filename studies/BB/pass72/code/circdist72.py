"""Bounded search for the lightest undetectable logical error of the joint mirror circuit of the pass (the qubit side
of the pass with the catalyst folded onto the controls), with stim's search_for_undetectable_logical_errors, as
studies/BB/baseline and gadgets/outer did for the memories.  The search explores only detection-event sets of size at
most K and error mechanisms of degree at most K, so its result is an upper bound on the circuit distance of the
qubit side, and no weight below it exists within those limits.

    python circdist72.py <pir> <q> [K]
"""
import json
import sys
import time

sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror  # noqa: E402

pir, q = sys.argv[1], float(sys.argv[2])
K = int(sys.argv[3]) if len(sys.argv) > 3 else 4
M = JointMirror(pir, q)
t0 = time.time()
errs = M.circuit.search_for_undetectable_logical_errors(dont_explore_detection_event_sets_with_size_above=K,
                                                        dont_explore_edges_with_degree_above=K,
                                                        dont_explore_edges_increasing_symptom_degree=False,
                                                        canonicalize_circuit_errors=True)
obs = set()
for e in errs:
    for t in e.dem_error_terms:
        if t.dem_target.is_logical_observable_id():
            obs.add(t.dem_target.val)
print(json.dumps(dict(pir=pir.split('/')[-1], K=K, weight=len(errs), observables=sorted(obs),
                      seconds=round(time.time() - t0, 1),
                      locations=[str(e.circuit_error_locations[0].tick_offset) for e in errs])))
