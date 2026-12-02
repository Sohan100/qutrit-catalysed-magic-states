CMP144 = ('--dec bposd:osd_order=0 --dec bposd:osd_order=7 --dec bposd:osd_order=10 --dec bplsd:lsd_order=0 '
          '--dec bplsd:lsd_order=7 --dec bposd:osd_order=10,max_iter=100 --dec bposd:osd_order=10,max_iter=10000 '
          '--dec bposd:osd_order=10,ms_scaling_factor=1.0 --dec bposd:osd_order=10,schedule=serial')
BASE = 'python run_mem.py --code 144 --noise SD6 --tag cmp --max-errors 100 --max-shots 1e8 '


def f(lines):
    out = []
    cmp_done = False
    for l in lines:
        if ('--code 72 ' in l or '--code 90 ' in l) and '--dec bposd:osd_order=10 ' in l and '--tag cmp' not in l:
            l = l.replace('--dec bposd:osd_order=10 ', '--dec bposd:osd_order=10,max_iter=10000 ')
        if '--code 144 --noise SD6' in l and '--tag cmp' in l:
            if not cmp_done:
                out.append(BASE + '--p 5e-3 --max-seconds 1500 --batch 200 ' + CMP144 +
                           ' --dec bposd:osd_order=10,bp_method=product_sum')
                out.append(BASE + '--p 3e-3 --max-seconds 1800 --batch 500 ' + CMP144)
                out.append(BASE + '--p 2e-3 1e-3 --max-seconds 900 --batch 500 ' + CMP144)
                out.append(BASE + '--p 5e-4 --max-seconds 300 --batch 500 ' + CMP144)
                cmp_done = True
            continue
        out.append(l)
    return out
