import re


def cap(l, s):
    return re.sub(r'--max-seconds \d+', '--max-seconds %d' % s, l)


def f(lines):
    out = []
    for l in lines:
        if '--code 144 --noise SI1000 --p 3e-3 ' in l:
            l = cap(l, 600)
        elif '--code 144 --noise SI1000 --p 2e-3 ' in l or '--code 144 --noise SI1000 --p 1.5e-3 ' in l:
            l = cap(l, 900)
        elif '--code 144 --noise SI1000 --p 1e-3 ' in l:
            l = cap(l, 600)
        elif '--code 90 ' in l and '--max-seconds 120' in l:
            l = cap(l, 60)
        elif '--code 144' in l and '--tag cmp ' in l and '--p 2e-3 1e-3' in l:
            l = cap(l, 600)
        out.append(l)
    return out
