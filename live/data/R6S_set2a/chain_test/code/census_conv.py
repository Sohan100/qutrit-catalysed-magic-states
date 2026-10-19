"""engine single-mode dump (one fault per shot) -> shot jsonl for s_post.py / s_dec.py plus a fault table (agent R3S)"""
import sys, json
src, out, ftab = sys.argv[1:4]
n = 0
faults = []
with open(src) as fh, open(out, 'w') as fo:
    for l in fh:
        l = l.strip()
        if not l:
            continue
        try:
            d = json.loads(l)
        except json.JSONDecodeError:
            d = json.loads(l + '}')
        s = d['shot']
        s['s'] = n
        fo.write(json.dumps(s) + '\n')
        faults.append([d['loc'], d['k'], d['op'], d['tick'], s.get('st')])
        n += 1
json.dump(faults, open(ftab, 'w'))
print('%d fault shots' % n)
