import glob, json, os, re, sys
J = sys.argv[1]
rows = []
for f in glob.glob(J + '/done/*.json'):
    if f.endswith('.result.json'):
        continue
    r = f[:-5] + '.result.json'
    if not os.path.exists(r):
        continue
    try:
        job = json.load(open(f)); res = json.load(open(r))
    except Exception:
        continue
    shots = None; pir = None; scripts = []
    for st in job.get('steps', []):
        if st[0] == 'protosim':
            pir = os.path.basename(st[1])
            for a in st:
                if a.startswith('shots='):
                    shots = int(a[6:])
        elif st[0] == 'python':
            scripts.append(os.path.basename(st[1]) if len(st) > 1 else '?')
            if any(s.endswith('r4run.py') for s in st[1:2]):
                pir = 'r4run:' + st[2] + ':' + st[3]; shots = int(st[5])
    rows.append((res.get('finished', ''), job['id'], pir, shots, res['seconds'], '+'.join(s.replace('.py', '') for s in scripts)))
rows.sort()
for r in rows[-int(sys.argv[2]):]:
    print('%s | %s | %s | %s | %.0f | %s' % r)
