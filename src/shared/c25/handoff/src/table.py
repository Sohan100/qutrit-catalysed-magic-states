"""Markdown tables of the hand-off production (agent G12) from `summarize.py --all out.json`.
    python3 table.py out.json [rules]        rules default: better,simple,pass"""
import json, sys

NAME = {'s2k': '2b', 's2qj': '2a', 'set1_baseline': '1'}


def pfmt(r):
    if r is None:
        return '-', '-'
    if r['UL']:
        p = '< %.1e' % r['P_hi']
    else:
        p = '%.1e' % r['P']
    v = '%.2g' % r['V_per_output'] if r.get('V_per_output') else '-'
    return '%s, k=%d' % (p, r['k']), v


def main():
    res = json.load(open(sys.argv[1]))
    rules = sys.argv[2].split(',') if len(sys.argv) > 2 else ['better', 'simple', 'pass']
    keys = sorted(res, key=lambda k: (['set1_baseline', 's2qj', 's2k'].index(k.split()[0]), k.split()[1],
                                      float(k.split()[2])))
    print('| set | noise | $p$ | rule | $N_{\\rm total}$ | accepted | yield | $P$ at the loosest cut | volume | '
          '$P$ at yield 10% | volume | $P$ at yield 1% | volume |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for k in keys:
        d, noise, p = k.split()
        for rule in rules:
            o = res[k].get(rule)
            if o is None:
                continue
            lo = o['loosest']
            p0, v0 = pfmt(lo); p1, v1 = pfmt(o['Y10']); p2, v2 = pfmt(o['Y1'])
            print('| %s | %s | %g | %s | %d | %d | %.3g | %s | %s | %s | %s | %s | %s |' % (
                NAME[d], noise, float(p), rule, o['N_total'], lo['n_acc'] if lo else 0, lo['A'] if lo else 0,
                p0, v0, p1, v1, p2, v2))


if __name__ == '__main__':
    main()
