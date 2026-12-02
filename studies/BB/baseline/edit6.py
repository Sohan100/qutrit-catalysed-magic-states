def f(lines):
    out = []
    for l in lines:
        if '--code 72 ' in l and '--p 3e-4 2e-4 1e-4' in l:
            l = l.replace('--max-seconds 600', '--max-seconds 300')
        if '--code 90 ' in l and '--p 1e-2 5e-3 3e-3 2e-3 1.5e-3 1e-3' in l:
            l = l.replace('--max-seconds 600', '--max-seconds 300')
        if '--code 90 ' in l and '--p 7e-4 5e-4 3e-4 2e-4 1e-4' in l:
            l = l.replace('--max-seconds 240', '--max-seconds 120')
        if '--code 144 --noise SI1000 --p 7e-4 5e-4' in l:
            l = l.replace('--max-seconds 600', '--max-seconds 300')
        if '--tag 2d' in l:
            l = l.replace('--max-seconds 600', '--max-seconds 300')
        if '--code 72 --noise SI1000 --p 2e-3 1e-3 5e-4 --tag cmp' in l:
            l = l.replace('--p 2e-3 1e-3 5e-4', '--p 2e-3 1e-3').replace('--max-seconds 900', '--max-seconds 600')
        out.append(l)
    return out
