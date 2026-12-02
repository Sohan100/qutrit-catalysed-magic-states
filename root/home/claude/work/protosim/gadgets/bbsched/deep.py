"""Deeper bounded stim search on one BB schedule: python3 deep.py <index> <max_event_set_size> <max_degree> <rounds>"""
import sys, os, time, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from gadgets.bbsched.eval_sched import sched_from_line, circuit
here = os.path.dirname(os.path.abspath(__file__))
lines = [l for l in open(os.path.join(here, 'all.txt')).read().split('\n') if l.strip()]
i = int(sys.argv[1]); size = int(sys.argv[2]); deg = int(sys.argv[3]); R = int(sys.argv[4])
s = sched_from_line(lines[i])
for basis in 'ZX':
    c = circuit(s, basis, rounds=R)
    t0 = time.time()
    e = c.search_for_undetectable_logical_errors(dont_explore_detection_event_sets_with_size_above=size,
        dont_explore_edges_with_degree_above=deg, dont_explore_edges_increasing_symptom_degree=False,
        canonicalize_circuit_errors=True)
    print(json.dumps(dict(i=i, basis=basis, R=R, size=size, deg=deg, found=len(e), sec=round(time.time() - t0, 1))),
          flush=True)
