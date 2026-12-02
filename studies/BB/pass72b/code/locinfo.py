"""print op, main tick, qudits (with names) of flat noise locations: python locinfo.py <pir> loc1 loc2 ..."""
import sys, json
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
PAIR = ('QDEP2', 'TDEP2', 'HDEP2')
pir = sys.argv[1]; want = set(int(x) for x in sys.argv[2:])
meta = json.load(open(pir[:-4] + '.meta.json')); qn = meta['qubit_names']; tn = meta['qutrit_names']
prot = json.load(open(pir[:-4] + '.protocol.json'))
flat = 0; tick = -1; blk = False
for L in open(pir):
    s = L.split()
    if not s: continue
    if s[0] == 'OFFLINE_BEGIN': blk = True
    if s[0] == 'OFFLINE_END': blk = False
    if s[0] == 'TICK' and not blk: tick = int(L.split('#')[1].split()[0])
    if s[0] in NOISE:
        tg = [int(x) for x in s[2:]]
        groups = [tg[k:k + 2] for k in range(0, len(tg), 2)] if s[0] in PAIR else [[x] for x in tg]
        for g in groups:
            if flat in want:
                if s[0].startswith('T'): names = ['t:' + tn[x] for x in g]
                elif s[0] == 'HDEP2': names = ['q:' + qn[g[0]], 't:' + tn[g[1]]]
                else: names = ['q:' + qn[x] for x in g]
                print(flat, s[0], 'tick', tick, 'tick_orig', meta['tick_orig'][tick], g, names)
            flat += 1
print('column', prot['outer']['column'], 'layers', [(L['gate'], L['r'], L['t0'], L['t1'], L.get('tf')) for L in prot['layers']])
print('phases', [(p['name'], p['t0'], p['t1']) for p in prot['phases']])
