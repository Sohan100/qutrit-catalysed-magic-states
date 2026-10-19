import gzip, json, sys
for fn in sys.argv[1:]:
    keys = {}; n = 0; nacc = 0
    for l in gzip.open(fn, 'rt'):
        l = l.strip()
        if not l:
            continue
        try:
            d = json.loads(l)
        except json.JSONDecodeError:
            d = json.loads(l + "}")
        s = d.get("shot", d)
        if s.get('st') not in ('accepted', 'completed') or 'fin' not in s:
            continue
        n += 1
        k = (tuple(s.get('det', [])), s['fx'], s['fz'])
        keys[k] = keys.get(k, 0) + 1
    triv = sum(v for k, v in keys.items() if not k[0] and '1' not in k[1] and '1' not in k[2])
    print(fn.split('/')[-1], 'rows', n, 'unique (det,fx,fz)', len(keys), 'trivial rows', triv)
