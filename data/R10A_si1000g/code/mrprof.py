"""R10A: measurement/reset tick profile of an SI1000 PIR.  For every compiled tick that holds a (noisy) measurement
or reset: which qudit groups measure or reset there, the orig tick and part, and how many idle qudits pay the 2p
resonator idle (QDEP1/TDEP1 at 2p), split by class (outer data, outer anc, copies, catalyst data, catalyst anc).
    python3 mrprof.py <pir> [--json out.json] [--quiet]"""
import sys, json, collections, re
args = sys.argv[1:]
jout = None; quiet = '--quiet' in args
if '--json' in args:
    i = args.index('--json'); jout = args[i + 1]; args = args[:i] + args[i + 2:]
args = [a for a in args if a != '--quiet']
pir = args[0]
meta = json.load(open(pir[:-4] + '.meta.json'))
qn, tn = meta['qubit_names'], meta['qutrit_names']
p = meta['noise']['p'] if isinstance(meta['noise'], dict) else 1e-3
def qcls(i):
    n = qn[i]
    if n.startswith('o_d'): return 'od'
    if n.startswith('o_z'): return 'oz'
    if n.startswith('o_x'): return 'ox'
    if '_c' in n: return 'cp'
    if n.startswith('f') or 'flag' in n: return 'fl'
    return 'q?'
def tcls(i):
    n = tn[i]
    if n.startswith('cat.d'): return 'cd'
    if n.startswith('cat.a'): return 'ca'
    if n.startswith('cat.b'): return 'cb'
    return 't?'
QM = ('M', 'MX', 'MR'); QR = ('R', 'RX'); TMS = ('TM', 'TMX'); TRS = ('TR', 'TRX')
ticks = []
cur = None
for line in open(pir):
    raw = line.rstrip('\n')
    s = raw.split('#')[0].strip()
    if raw.startswith('TICK'):
        m = re.search(r'orig (\d+) (\S+)', raw)
        blk = 'block' in raw
        cur = dict(orig=int(m.group(1)) if m else -1, part=m.group(2).rstrip(')') if m else '?', blk=blk,
                   meas=collections.Counter(), reset=collections.Counter(), res=collections.Counter(), idle=collections.Counter(),
                   ops=collections.Counter())
        ticks.append(cur); continue
    if not s or cur is None:
        continue
    tok = s.split(); op = tok[0]
    if op in QM:
        for x in tok[1:]: cur['meas'][qcls(int(x))] += 1
    elif op in QR:
        for x in tok[1:]: cur['reset'][qcls(int(x))] += 1
    elif op in TMS:
        for x in tok[1:]: cur['meas'][tcls(int(x))] += 1
    elif op in TRS:
        for x in tok[1:]: cur['reset'][tcls(int(x))] += 1
    elif op in ('QDEP1', 'TDEP1') and abs(float(tok[1]) - 2 * p) < 1e-12:
        for x in tok[2:]:
            cur['res'][qcls(int(x)) if op == 'QDEP1' else tcls(int(x))] += 1
    elif op in ('QDEP1', 'TDEP1') and abs(float(tok[1]) - p / 10) < 1e-15:
        pass
    elif op not in ('QDEP2', 'TDEP2', 'HDEP2', 'QXERR', 'QZERR', 'TXERR', 'TZERR', 'DET', 'OBS', 'RTDEC', 'QLINK_CAT', 'QLINK_CATBLOCK',
                    'QLINK_OUTX', 'QLINK_FINAL', 'OFFLINE_BEGIN', 'OFFLINE_END', 'CQZ', 'CQX', 'BRANCHQ', 'TQZ', 'TQX'):
        cur['ops'][op] += 1
rows = []
tot = collections.Counter(); nmr = 0
for t, c in enumerate(ticks):
    if not (c['meas'] or c['reset']):
        continue
    nmr += 1
    nres = sum(c['res'].values())
    tot.update(c['res'])
    who = ' '.join('M:%s%d' % (k, v) for k, v in sorted(c['meas'].items())) + ' ' + ' '.join('R:%s%d' % (k, v) for k, v in sorted(c['reset'].items()))
    rows.append(dict(tick=t, orig=c['orig'], part=c['part'], blk=c['blk'], meas=dict(c['meas']), reset=dict(c['reset']),
                     res=dict(c['res']), nres=nres))
    if not quiet:
        print('t%3d o%3d %-9s %-40s pay2p %3d  %s' % (t, c['orig'], c['part'][:9], who.strip(), nres,
              ' '.join('%s%d' % (k, v) for k, v in sorted(c['res'].items()))))
S = sum(r['nres'] for r in rows)
print('PIR', pir.split('/')[-1], 'ticks', len(ticks), 'meas/reset ticks', nmr, 'resonator idle locations', S,
      'summed rate %.4f' % (S * 2 * p), 'by class', dict(sorted(tot.items())))
if jout:
    json.dump(dict(pir=pir, ticks=len(ticks), nmr=nmr, total=S, by_class=dict(tot), rows=rows), open(jout, 'w'), indent=0)
