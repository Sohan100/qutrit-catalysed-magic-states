"""results.csv and single_fault.csv of studies/BB/pass72 from the boards (score72.py), the single-fault files
(single72.py), the pair tests (pairs72.py) and the reference numbers of the surface design and cultivation.

    python tables72.py
Reference numbers (the final boards of notes/catalyst-vs-cultivation-2026-10-18.md and studies/R12R_rtcorr/
REPORT.md, end to end with growth into an 11 x 11 code; cultivation d1 = 3 yields from the same boards, its
volume per output = EV / yield with EV per attempt from studies/ORCH/cc/sweep/cultvol/ev.json).  The file
studies/ORCH/cc/figs/vs_p_prelim_numbers.txt named in the task does not exist on the cluster.
"""
import glob
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P72 = os.path.normpath(os.path.join(HERE, '..'))

SURFACE = {   # yield at P <= 1e-5, 3e-6, 1e-6 (failures), V/out range
    ('SI1000', 0.001): ([0.4300, 0.3906, 0.3555], [24, 6, 2], '4.7k-5.6k'),
    ('SI1000', 0.0005): ([0.6998, 0.6939, 0.6530], [53, 15, 4], '3.3k-3.5k'),
    ('SD6', 0.001): ([0.4356, 0.3499, 0.2881], [15, 3, 1], '4.1k-6.3k'),
    ('SD6', 0.0005): ([0.7231, 0.6853, 0.6743], [56, 11, 4], '3.0k-3.2k'),
}
CULT = {      # cultivation d1 = 3 yields at the three targets (None: not reached)
    ('SI1000', 0.001): [0.411, 0.292, None],
    ('SI1000', 0.0005): [0.6971, 0.6710, 0.6373],
    ('SD6', 0.001): [0.395, None, None],
    ('SD6', 0.0005): [0.7126, 0.6752, 0.6424],
}


def cult_ev():
    ev = json.load(open('@QCAT_ROOT@/studies/ORCH/cc/sweep/cultvol/ev.json'))
    out = {}
    for e in ev:
        if e['d1'] == 3:
            out[('SD6' if e['noise'] == 'uniform' else 'SI1000', e['p'])] = e['EV']
    return out


def main():
    EV = cult_ev()
    lines = ['design,first_stage_rule,noise,p,attempts,catalyst_accepted,G_op_dB,target,yield,P,k,P90,cut_dB,'
             'qudit_rounds_per_output,surface_yield,surface_k,surface_V_out,cultivation_yield,cultivation_V_out']
    for f in sorted(glob.glob(os.path.join(P72, 'out', 'prod', 'board_*.json'))):
        b = json.load(open(f))
        key = (b['noise'], b['p'])
        for i, t in enumerate(('loose', '1e-05', '3e-06', '1e-06')):
            c = b.get(t)
            sy = sk = sv = cy = cv = ''
            if t != 'loose':
                sy = '%.4f' % SURFACE[key][0][i - 1]
                sk = str(SURFACE[key][1][i - 1])
                sv = SURFACE[key][2]
                cyv = CULT[key][i - 1]
                cy = 'none' if cyv is None else '%.4f' % cyv
                cv = '' if cyv is None else '%.0f' % (EV[key] / cyv)
            if c is None:
                lines.append('p72,%s,%s,%g,%d,%d,%.0f,%s,none,,,,,,%s,%s,%s,%s,%s' % (
                    b['rule'], b['noise'], b['p'], b['N'], b['info']['n_acc'], b['G_op_dB'], t, sy, sk, sv, cy, cv))
                continue
            lines.append('p72,%s,%s,%g,%d,%d,%.0f,%s,%.5f,%.3e,%d,%.3e,%.1f,%.0f,%s,%s,%s,%s,%s' % (
                b['rule'], b['noise'], b['p'], b['N'], b['info']['n_acc'], b['G_op_dB'], t, c['Y'], max(c['P'], 0.0), c['k'], c['P90'],
                c['cut_dB'], c['V_out'], sy, sk, sv, cy, cv))
    open(os.path.join(P72, 'results.csv'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    # single faults
    sl = ['noise,p,faults,strict_accepted_no_detector,decoded_accepted,aborted_post_selected,catalyst_rule,'
          'lambda_not_1,wrong_after_decoding,wrong_at_operating_cut,engine_strict_bad']
    for f in sorted(glob.glob(os.path.join(P72, 'out', 'single', 'sf.*.npz'))):
        z = np.load(f)
        st = z['status']
        F = z['F']
        bad = (st <= 1) & (1 - F > 1e-6)
        noise, p = os.path.basename(f)[3:-4].split('.', 1)
        sl.append('%s,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d' % (noise, p, len(st), (st == 0).sum(), (st == 1).sum(),
                                                       (st == 2).sum(), (st == 3).sum(), (st == 4).sum(),
                                                       bad.sum(), bad.sum(), json.loads(str(z['engine']))['faults_bad']))
    for f in sorted(glob.glob(os.path.join(P72, 'out', 'pairs', 'pairs.*.0.001.json'))):
        r = json.load(open(f))
        for kind in ('window', 'random'):
            x = r[kind]
            sl.append('# pairs %s %s: %d fault pairs x %d shots, %d shots accepted, %d wrong' % (
                r['pir'], kind, x['lists'], x['shots'] // max(1, x['lists']), x['ok'], x['wrong']))
    open(os.path.join(P72, 'single_fault.csv'), 'w').write('\n'.join(sl) + '\n')
    print('\n'.join(sl))


if __name__ == '__main__':
    main()
