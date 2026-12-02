def f(lines):
    out = []
    seen_1e3 = False
    for l in lines:
        if '--code 144 --noise SD6 --p 1e-3 --dec' in l and '--tag grid' in l:
            if seen_1e3:
                continue
            seen_1e3 = True
            out.append(l)
        elif '--code 144 --noise SD6 --p 2e-3 --dec' in l and '--tag grid' in l:
            out += [l, l]
        elif '--code 144 --noise SD6 --p 1.5e-3 --dec' in l and '--tag grid' in l:
            l2 = l.replace('--max-seconds 900', '--max-seconds 1200')
            out += [l2, l2]
        else:
            out.append(l)
    return out
