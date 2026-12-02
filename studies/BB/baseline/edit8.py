import re

BATCH = {1e-2: 50, 5e-3: 200, 3e-3: 1000, 2e-3: 4000, 1.5e-3: 10000}

KILLED = ('python run_mem.py --code 72 --noise SD6 --p 1e-2 5e-3 3e-3 2e-3 1.5e-3 1e-3 7e-4 5e-4 '
          '--dec bposd:osd_order=10,max_iter=10000 --tag grid --max-errors 100 --max-shots 1e8 --max-seconds 600 '
          '--batch 10000')


def split(l):
    m = re.search(r'--p ((?:[0-9.e-]+ )+)', l)
    if not m or 'run_mem.py' not in l:
        return [l]
    ps = m.group(1).split()
    if len(ps) == 1 and float(ps[0]) not in BATCH:
        return [l]
    out = []
    for p in ps:
        b = BATCH.get(float(p), 10000)
        new = l.replace(m.group(0), '--p %s ' % p)
        new = re.sub(r'--batch \d+', '--batch %d' % b, new)
        out.append(new)
    return out


def f(lines):
    out = []
    for l in [KILLED] + lines:
        if '--tag cmp' in l and '--code 144' in l and '--p 5e-3' in l:
            l = l.replace(' --dec bposd:osd_order=10,bp_method=product_sum', '')
            l = l.replace(' --dec bposd:osd_order=10,max_iter=10000', '')
            l = re.sub(r'--batch \d+', '--batch 100', l).replace('--max-seconds 1500', '--max-seconds 1200')
            out.append(l)
            out.append('python run_mem.py --code 144 --noise SD6 --tag cmp_ps --max-errors 100 --max-shots 1e8 '
                       '--p 3e-3 --max-seconds 400 --batch 200 --dec bposd:osd_order=10 '
                       '--dec bposd:osd_order=10,bp_method=product_sum')
            continue
        if '--tag cmp' in l and '--code 144' in l and '--p 3e-3' in l:
            out.append(re.sub(r'--batch \d+', '--batch 200', l))
            continue
        if '--tag cmp' in l:
            out.append(l)
            continue
        if '--code 144' in l and '--p 1e-2 5e-3' in l:
            out += split(l)
            continue
        if ('--code 72' in l or '--code 90' in l) and ('--tag grid' in l or '--tag 2d' in l):
            out += split(l)
            continue
        out.append(l)
    return out
