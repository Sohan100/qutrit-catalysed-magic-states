"""Stage 2: evaluate R=1 survivors on full d-round memories (R=6), both bases, bounded stim search."""
import sys, os, time, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from gadgets.bbsched.eval_sched import sched_from_line, circuit, distance
here = os.path.dirname(os.path.abspath(__file__))
lines = [l for l in open(os.path.join(here, 'all.txt')).read().split('\n') if l.strip()]
good = json.load(open(os.path.join(here, 'good_R1.json')))
R = int(sys.argv[1]); N = int(sys.argv[2]); maxsec = float(sys.argv[3])
out = open(os.path.join(here, 'stage2_R%d.jsonl' % R), 'a')
t0 = time.time()
for i in good[:N]:
    s = sched_from_line(lines[i])
    res = {}
    for basis in 'ZX':
        c = circuit(s, basis, rounds=R)
        n, dt, _ = distance(c)
        res[basis] = n
        if n < 6: break
    out.write(json.dumps(dict(i=i, R=R, **res)) + '\n'); out.flush()
    print(i, res, flush=True)
    if time.time() - t0 > maxsec: break
