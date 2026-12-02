"""Deep screen: R=1 memory, stim search with event sets <= 6, degree <= 8, over the shallow survivors."""
import sys, os, time, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from gadgets.bbsched.eval_sched import sched_from_line, circuit
here = os.path.dirname(os.path.abspath(__file__))
lines = [l for l in open(os.path.join(here, 'all.txt')).read().split('\n') if l.strip()]
good = json.load(open(os.path.join(here, 'good_R1.json')))
start = int(sys.argv[1]); maxsec = float(sys.argv[2])
out = open(os.path.join(here, 'deep_screen_R1.jsonl'), 'a')
t0 = time.time()
for i in good[start:]:
    s = sched_from_line(lines[i])
    res = {}
    for basis in 'ZX':
        c = circuit(s, basis, rounds=1)
        e = c.search_for_undetectable_logical_errors(dont_explore_detection_event_sets_with_size_above=6,
            dont_explore_edges_with_degree_above=8, dont_explore_edges_increasing_symptom_degree=False,
            canonicalize_circuit_errors=True)
        res[basis] = len(e)
        if len(e) < 6: break
    out.write(json.dumps(dict(i=i, **res)) + '\n'); out.flush()
    if time.time() - t0 > maxsec: break
