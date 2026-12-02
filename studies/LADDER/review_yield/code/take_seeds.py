"""Append n new engine seeds (from 300001 up, never reusing a listed one) to studies/LADDER/seeds.txt with a note.
    python3 take_seeds.py <n> <note ...>     prints the seeds"""
import fcntl, sys
SEEDS = '@QCAT_ROOT@/studies/LADDER/seeds.txt'
n, note = int(sys.argv[1]), ' '.join(sys.argv[2:])
with open(SEEDS, 'a+') as fh:
    fcntl.flock(fh, fcntl.LOCK_EX)
    fh.seek(0)
    used = set()
    for l in fh:
        f = l.split()
        if f and f[0].isdigit():
            used.add(int(f[0]))
    s = max([x for x in used if x >= 300001] + [300000]) + 1
    out = []
    while len(out) < n:
        if s not in used:
            out.append(s)
        s += 1
    fh.seek(0, 2)
    for s in out:
        fh.write('%d %s\n' % (s, note))
print(' '.join(map(str, out)))
