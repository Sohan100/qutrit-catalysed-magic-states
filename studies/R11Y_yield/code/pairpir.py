"""R10A2: PIR with noise only on chosen qudit classes, for targeted pair tests in engine strat mode (k=2).
    python3 pairpir.py <in.pir> <out.pir> <classes, e.g. cp,cd,ca,cb>
Qubit classes: od oz ox cp; qutrit classes: cd ca cb.  One-qudit noise lines keep the targets in the classes; two-qudit
lines (QDEP2, TDEP2, HDEP2) keep a pair when either member is in the classes.  Rates and channels are unchanged.
The meta/json side files are copied with the new stem (the decoders must still be built from the original PIR)."""
import sys, json, shutil, glob, os
src, dst, cls = sys.argv[1], sys.argv[2], set(sys.argv[3].split(','))
meta = json.load(open(src[:-4] + '.meta.json'))
qn, tn = meta['qubit_names'], meta['qutrit_names']
def qc(i):
    n = qn[i]
    return 'od' if n.startswith('o_d') else 'oz' if n.startswith('o_z') else 'ox' if n.startswith('o_x') else 'cp' if '_c' in n else 'q?'
def tc(i):
    n = tn[i]
    return 'cd' if n.startswith('cat.d') else 'ca' if n.startswith('cat.a') else 'cb' if n.startswith('cat.b') else 't?'
Q1 = ('QDEP1', 'QXERR', 'QZERR'); T1 = ('TDEP1', 'TXERR', 'TZERR')
out = []; kept = dropped = 0
for L in open(src):
    s = L.rstrip('\n'); tok = s.split('#')[0].split()
    if tok and tok[0] in Q1 + T1 + ('QDEP2', 'TDEP2', 'HDEP2'):
        op, r, xs = tok[0], tok[1], [int(x) for x in tok[2:]]
        if op in Q1:
            keep = [x for x in xs if qc(x) in cls]
        elif op in T1:
            keep = [x for x in xs if tc(x) in cls]
        else:
            keep = []
            for a, b in zip(xs[0::2], xs[1::2]):
                ca = qc(a) if op in ('QDEP2', 'HDEP2') else tc(a)
                cb = qc(b) if op == 'QDEP2' else tc(b)
                if ca in cls or cb in cls:
                    keep += [a, b]
        kept += len(keep); dropped += len(xs) - len(keep)
        if keep:
            out.append('%s %s %s' % (op, r, ' '.join(map(str, keep))))
        continue
    out.append(s)
open(dst, 'w').write('\n'.join(out) + '\n')
sd, dd = src[:-4], dst[:-4]
for f in glob.glob(sd + '.*.json'):
    shutil.copy(f, dd + f[len(sd):])
print('kept', kept, 'dropped', dropped)
