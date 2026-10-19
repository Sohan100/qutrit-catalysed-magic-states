"""R10A2 first-order noise budget of a PIR: expected number of faults per attempt by qudit class and noise kind.
Catalyst qutrits (cd, ca, cb): any non-identity Pauli on the qutrit.  Copies (cp): flag-relevant faults (X or Y on the
copy).  Outer qubits (od, oz, ox): any non-identity Pauli.  The 2p one-qudit lines in a tick with a measurement or reset
are the resonator idle.     python3 budget.py <pir> [--json out]"""
import sys, json, re, collections
args = sys.argv[1:]; jout = None
if '--json' in args:
    i = args.index('--json'); jout = args[i + 1]; args = args[:i] + args[i + 2:]
pir = args[0]
meta = json.load(open(pir[:-4] + '.meta.json'))
qn, tn = meta['qubit_names'], meta['qutrit_names']
p = meta['noise']['p'] if isinstance(meta['noise'], dict) else 1e-3
def qc(i):
    n = qn[i]
    return 'od' if n.startswith('o_d') else 'oz' if n.startswith('o_z') else 'ox' if n.startswith('o_x') else 'cp' if '_c' in n else 'q?'
def tc(i):
    n = tn[i]
    return 'cd' if n.startswith('cat.d') else 'ca' if n.startswith('cat.a') else 'cb' if n.startswith('cat.b') else 't?'
B = collections.Counter()
tick_has_mr = False
lines = open(pir).read().split('\n')
# first pass: ticks with a measurement or reset
mr = set(); t = -1
for L in lines:
    if L.startswith('TICK'):
        t += 1; continue
    s = L.split('#')[0].split()
    if s and s[0] in ('M', 'MX', 'R', 'RX', 'TM', 'TMX', 'TR', 'TRX'):
        mr.add(t)
t = -1
for L in lines:
    if L.startswith('TICK'):
        t += 1; continue
    s = L.split('#')[0].split()
    if not s:
        continue
    op = s[0]
    if op == 'QDEP1' or op == 'TDEP1':
        r = float(s[1]); kind = 'res' if abs(r - 2 * p) < 1e-12 else ('idle' if abs(r - p / 10) < 1e-15 else 'g1')
        for x in s[2:]:
            x = int(x)
            if op == 'QDEP1':
                c = qc(x); w = r * (2 / 3 if c == 'cp' else 1)
            else:
                c = tc(x); w = r
            B[(c, kind)] += w
    elif op == 'QDEP2':
        r = float(s[1]); xs = [int(x) for x in s[2:]]
        for x in xs:
            c = qc(x); B[(c, 'g2')] += r * (8 / 15 if c == 'cp' else 12 / 15)
    elif op == 'TDEP2':
        r = float(s[1])
        for x in s[2:]:
            B[(tc(int(x)), 'g2')] += r * 72 / 80
    elif op == 'HDEP2':
        r = float(s[1]); xs = [int(x) for x in s[2:]]
        for a, b in zip(xs[0::2], xs[1::2]):
            c = qc(a); B[(c, 'cc')] += r * (18 / 35 if c == 'cp' else 27 / 35)
            B[(tc(b), 'cc')] += r * 32 / 35
    elif op in ('QXERR', 'QZERR'):
        r = float(s[1])
        for x in s[2:]:
            c = qc(int(x))
            if c == 'cp' and op == 'QZERR':
                continue
            B[(c, 'mr')] += r
    elif op in ('TXERR', 'TZERR'):
        r = float(s[1])
        for x in s[2:]:
            B[(tc(int(x)), 'mr')] += r
cls = sorted(set(c for c, _ in B)); kinds = ('g2', 'cc', 'g1', 'idle', 'res', 'mr')
print('%-5s' % 'cls' + ''.join('%8s' % k for k in kinds) + '%8s' % 'total')
tot = {}
for c in cls:
    row = [B[(c, k)] for k in kinds]; tot[c] = sum(row)
    print('%-5s' % c + ''.join('%8.4f' % v for v in row) + '%8.4f' % sum(row))
print('catalyst (cd+ca+cb) %.4f   copies X-type %.4f   outer %.4f' % (sum(tot.get(c, 0) for c in ('cd', 'ca', 'cb')), tot.get('cp', 0),
      sum(tot.get(c, 0) for c in ('od', 'oz', 'ox'))))
if jout:
    json.dump({'%s:%s' % k: v for k, v in B.items()}, open(jout, 'w'), indent=0)
