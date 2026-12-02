"""results.csv and single_fault.csv of studies/BB/pass72b from the boards (score72.py), the census files (census72.py)
and the reference numbers of pass72, the surface design and the review's prediction.

    python tables72b.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.normpath(os.path.join(HERE, '..'))
POINTS = [('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')]
# pass72 (studies/BB/pass72/results.csv, rule b at the loosest cut) and the surface design at P <= 1e-5
# (notes/catalyst-vs-cultivation-2026-10-18.md, as pass72's tables72.py)
PASS72 = {('SD6', '0.0005'): (0.1809, 4.9e-4, 20, 5.28e4), ('SD6', '0.001'): (0.0330, 4.2e-3, 32, 3.47e5),
          ('SI1000', '0.0005'): (0.1166, 3.6e-4, 9, 8.25e4), ('SI1000', '0.001'): (0.0125, 2.4e-3, 7, 9.75e5)}
SURFACE = {('SD6', '0.0005'): (0.7231, '3.0k-3.2k'), ('SD6', '0.001'): (0.4356, '4.1k-6.3k'),
           ('SI1000', '0.0005'): (0.6998, '3.3k-3.5k'), ('SI1000', '0.001'): (0.4300, '4.7k-5.6k')}


def main():
    rows = ['design,first_stage_rule,noise,p,attempts,catalyst_accepted,G_op_dB,target,yield,P,k,P90,cut_dB,'
            'qudit_rounds_per_attempt,qudit_rounds_per_output,pass72_yield_loose,pass72_P_loose,surface_yield_1e-5,'
            'surface_V_out']
    for noise, p in POINTS:
        for rule in ('a', 'b'):
            f = os.path.join(P, 'out', 'prod', 'board_%s.%s.%s.json' % (rule, noise, p))
            if not os.path.exists(f):
                continue
            b = json.load(open(f))
            N = b['N']
            for tgt in ('loose', '1e-05', '3e-06', '1e-06'):
                c = b.get(tgt)
                ref = PASS72[(noise, p)] if tgt == 'loose' else ('', '', '', '')
                sref = SURFACE[(noise, p)] if tgt == '1e-05' else ('', '')
                if c is None:
                    rows.append('p72b,%s,%s,%s,%d,%d,%g,%s,none,,,,,%.0f,,%s,%s,%s,%s' % (
                        rule, noise, p, N, b['info']['n_acc'], b['G_op_dB'], tgt, b['V'] / N, ref[0], ref[1],
                        sref[0], sref[1]))
                    continue
                rows.append('p72b,%s,%s,%s,%d,%d,%g,%s,%.5f,%.3e,%d,%.3e,%.1f,%.0f,%.0f,%s,%s,%s,%s' % (
                    rule, noise, p, N, b['info']['n_acc'], b['G_op_dB'], tgt, c['Y'], c['P'], c['k'], c['P90'],
                    c['cut_dB'], b['V'] / N, c['V_out'], ref[0], ref[1], sref[0], sref[1]))
    open(os.path.join(P, 'results.csv'), 'w').write('\n'.join(rows) + '\n')
    sf = ['noise,p,draws_per_fault,faults,shots,accepted_shots,rejected_post_selected,rejected_tl2s,'
          'rejected_final_syndrome,rejected_lambda,accepted_and_wrong_shots,faults_wrong,B,exp_minus_Bp']
    for noise in ('SD6', 'SI1000'):
        f = os.path.join(P, 'checks', 'census.%s.json' % noise)
        if not os.path.exists(f):
            continue
        c = json.load(open(f))
        s = c['status_counts']
        sf.append('%s,%g,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.1f,%.4f' % (
            noise, c['p'], c['samples'], c['faults_in_files'], c['shots'], s['0'] if '0' in s else s.get(0, 0),
            s.get('2', s.get(2, 0)), s.get('3', s.get(3, 0)), s.get('4', s.get(4, 0)), s.get('5', s.get(5, 0)),
            c['accepted_wrong_shots'], c['faults_wrong'], c['B'], c['exp_minus_Bp']))
    open(os.path.join(P, 'single_fault.csv'), 'w').write('\n'.join(sf) + '\n')
    print('\n'.join(rows))
    print('\n'.join(sf))


if __name__ == '__main__':
    main()
