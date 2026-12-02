"""Assemble the benchmark write-up from the text parts and tables generated from the CSV outputs.

  BBDEC_DIR=... python assemble.py PARTS_DIR OUT_FILE
"""
import sys
sys.dont_write_bytecode = True
import contextlib
import csv
import io
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import report_tables as RT  # noqa: E402

D = RT.D
parts, out = sys.argv[1], sys.argv[2]


def cap(fn):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        fn()
    return buf.getvalue().strip()


def rows(name):
    return RT.rows(name)


def ref_table():
    R = rows('reference_audit.csv')
    res = {(r['decoder']): r for r in rows('results.csv')
           if (r['code'], r['noise'], r['p'], r['basis']) == ('72', 'SD6', '0.002', 'Z')}
    sel = [r for r in R if (r['code'], r['noise'], r['p']) == ('72', 'SD6', '0.002')]
    if not sel:
        return '(no reference data)'
    by = {}
    for r in sel:
        by.setdefault(r['reference'], {})[r['decoder']] = r
    N = sel[0]['N']
    U = sel[0]['U']
    lines = ['| Decoder or reference | Block failures on the %s shared shots | Logical-0 failures | Mean CPU per shot |'
             % format(int(N), ','), '|---|---|---|---|']
    for ref, lab in (('tess_full', 'Tesseract on the full DEM (joint reference)'),
                     ('relay_xyz', 'Relay-BP-5 on the full DEM (XYZ Relay-BP)')):
        if ref in by:
            r = by[ref]['relay']
            cost = {'tess_full': 'about 0.9 s on random shots, %.1f s on these' % float(r['ref_cpu_mean_s']),
                    'relay_xyz': 'about 0.34 s on random shots, %.1f s on these' % float(r['ref_cpu_mean_s'])}[ref]
            lines.append('| %s | %s | %s | %s |' % (lab, r['ref_fail_in_U'], r['ref_fail0_total_est'].split('.')[0], cost))
    any_ref = next(iter(by.values()))
    for d in ['gari', 'gari8', 'tess', 'relay', 'beam64', 'beam8', 'bposd', 'relay1', 'bplsd']:
        if d in any_ref:
            r = any_ref[d]
            cpu = res[d]['cpu_ms_per_shot'] if d in res else ''
            lines.append('| %s | %s | %s | %.3g ms |' % (RT.NAME.get(d, d), r['dec_fail_total'], r['dec_fail0_total'],
                                                       float(cpu)))
    t = '\n'.join(lines)
    t += ('\n\nOverlap on the %s union shots, as (failures the joint reference fixes) / (failures both make) / '
          '(failures only the reference makes):\n\n' % U)
    t += '| Decoder | Tesseract, full DEM | XYZ Relay-BP | ILP on 80 union shots |\n|---|---|---|---|\n'
    for d in ['gari', 'gari8', 'tess', 'relay', 'beam64', 'bposd', 'relay1', 'bplsd']:
        cells = []
        for ref in ('tess_full', 'relay_xyz', 'ilp_mle'):
            r = by.get(ref, {}).get(d)
            cells.append('%s / %s / %s' % (r['ref_fixes_dec_fail'], r['both_fail'], r['ref_only_fail']) if r else '')
        if any(cells):
            t += '| %s | %s |\n' % (RT.NAME.get(d, d), ' | '.join(cells))
    return t.strip()


def xcheck():
    R = rows('results.csv')
    z = {r['decoder']: r for r in R if (r['code'], r['noise'], r['p'], r['basis']) == ('72', 'SD6', '0.002', 'Z')}
    x = {r['decoder']: r for r in R if (r['code'], r['noise'], r['p'], r['basis']) == ('72', 'SD6', '0.002', 'X')}
    if not x:
        return 'The X-basis runs did not finish in time.'
    t = ('\n\n| Decoder | X basis: block per round (failures, shots) | Z basis: block per round | X basis: logical-0 per shot | '
         'Z basis: logical-0 per shot |\n|---|---|---|---|---|\n')
    for d in ['gari8', 'tess', 'relay', 'bposd']:
        if d in x and d in z:
            t += '| %s | %s (%s, %s) | %s | %s | %s |\n' % (RT.NAME[d], RT.e(x[d]['LER_round']), x[d]['fail_block'],
                                                       x[d]['shots'], RT.e(z[d]['LER_round']), RT.e(x[d]['P_L_obs0']),
                                                       RT.e(z[d]['P_L_obs0']))
    return t


def main():
    txt = {}
    for name in ('answer', 'results', 'refs', 'soft', 'speed', 'setup', 'limits', 'files'):
        p = os.path.join(parts, 'part_%s.txt' % name)
        txt[name] = open(p, encoding='utf-8').read().strip() if os.path.exists(p) else ''
    txt['results'] = txt['results'].replace('POINTTABLES', cap(RT.point_tables)).replace('XCHECK', xcheck())
    txt['refs'] = txt['refs'].replace('REFTABLE', ref_table())
    txt['soft'] = txt['soft'].replace('SOFTTABLE', cap(RT.soft_table))
    txt['speed'] = txt['speed'].replace('TIMETABLE', cap(RT.timing_table))
    body = '\n\n'.join(txt[k] for k in ('answer', 'results', 'refs', 'soft', 'speed', 'setup', 'limits', 'files')
                       if txt[k])
    with open(out, 'w', encoding='utf-8') as f:
        f.write(body + '\n')
    print('wrote', out, len(body))


if __name__ == '__main__':
    main()
