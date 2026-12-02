"""Screen BB schedules: circuit distance of short memories (rounds=R) in both bases, random sample."""
import sys, os, time, random, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from gadgets.bbsched.eval_sched import sched_from_line, circuit, distance
here = os.path.dirname(os.path.abspath(__file__))
lines = [l for l in open(os.path.join(here, 'all.txt')).read().split('\n') if l.strip()]
R = int(sys.argv[1]); N = int(sys.argv[2]); seed = int(sys.argv[3]); maxsec = float(sys.argv[4])
random.seed(seed)
idx = random.sample(range(len(lines)), N)
out = open(os.path.join(here, 'screen_R%d_s%d.jsonl' % (R, seed)), 'a')
t0 = time.time()
for i in idx:
    s = sched_from_line(lines[i])
    res = {}
    for basis in 'ZX':
        c = circuit(s, basis, rounds=R)
        n, dt, _ = distance(c)
        res[basis] = n
        if n < 5: break
    rec = dict(i=i, R=R, **res)
    out.write(json.dumps(rec) + '\n'); out.flush()
    if time.time() - t0 > maxsec: break
