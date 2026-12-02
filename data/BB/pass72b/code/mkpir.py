"""Build the pass72b PIRs (data/BB/pass72b/pir/<name>_<noise>_<p>.pir and side files).

    python mkpir.py <noise> <p> [name] [knob overrides as JSON]

pass72b is pass72 (data/BB/pass72/code/mkpir.py) with three changes, as follows:
  1. catalyst: the 5x3 qutrit surface code (qsurf:5:3, 15 data qutrits, 14 checks with two alternating ancilla sets)
     in detect mode with absolute cycle detectors, as the LADDER o7c53 points, instead of [[19,1,6]]_3 with Steane
     factories. Control groups are five groups of three qutrits, [[1,7,12],[4,10,14],[0,5,8],[2,9,13],[3,6,11]]
     (LADDER o7c53_g5, g_X = 2), so a layer has five controls (the column qubit and four copies) and three CC ticks.
     A full catalyst cycle runs after layers 1, 3, 4, 5 and 6 of each gate (cat_pattern [0, 2, 3, 4, 5]), which gives
     c = 5 Z readouts during gate 2 and makes every half-cancelled window of five or six layers cost at least four
     faults (REPORT.md, screening). One preparation cycle whose detectors join the tl2s series. The acceptance rule
     is the surface design's tl2s (accept72.py);
  2. outer cadence: no outer round inside the gates (pass72's zevery:3 is dropped), one full round between the gates;
  3. schedule: colz, the three Z checks of each column qubit measured right before and right after its layer
     (build72.py), the round between the gates taking that role for the last gate-1 columns when it can.
Everything else is pass72's: outer bb72:0 with the depth-7 schedule and column order [7, 8, 27, 9, 10, 29], two
full preparation rounds, no post-selection on outer detectors, SD6 fresh flagged copies per layer, SI1000 reused copy
pools flagged once in ticks that already measure, global resonator rule for SI1000. The screening that fixed the
knobs below is in logs/screen_v*.jsonl and REPORT.md.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PASS72 = os.path.normpath(os.path.join(HERE, '..'))      # = data/BB/pass72b (name kept for the copied scripts)
PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTOSIM)
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

GROUPS = [[1, 7, 12], [4, 10, 14], [0, 5, 8], [2, 9, 13], [3, 6, 11]]

KNOBS = dict(control='seq:5', groups=GROUPS, blocks='jit', strip='unfan', outer_ec='fmid:1',
             catalyst='qsurf:5:3', cat_mode='detect', outer='bb72:0', prep_rounds=2, post_rounds=0,
             final_rounds=0, cat_prep_cycles=1, last_ec=True, seed=0, outer_ps=False, prep_full=True,
             cat_ps='prep', flag_ps=True, cat_abs=True, cat_every=1, cat_pattern=[0, 2, 3, 4, 5], cat_end='none',
             cat_anc_sets=2, cat_prep_soft=True, cat_double=False, pipe=True, tight=True, zevery_full=False,
             zskip_end=False, early_fo=False, copy_flags=False, col_perm=[0, 1, 4, 2, 3, 5], alap_resets=True,
             colz=True, colz_slack=3, colz_align=False, colz_fmid_cols=2, cat_meas_cc=True, shift_meas=True)
NOISE_KNOBS = {
    'SD6': dict(strip='unfan', npool_unfan=6, flag_ps=True, copy_flags=False, npool=None),
    'SI1000': dict(strip='unfan:reuse', npool=2, copy_reset='late', copy_flags='early', flag_ps=False,
                   npool_unfan=None, alap_resets=False, colz_align=True, colz_align_wait=3, cpf_nowait=True,
                   colz_rm_align=True, colz_rm_wait=10),
}


def build(noise, p, name='p72b', over=None, outdir=None):
    import build72
    k = dict(KNOBS)
    k.update(NOISE_KNOBS[noise])
    if over:
        k.update(over)
    outdir = outdir or os.path.join(PASS72, 'pir')
    path = os.path.join(outdir, '%s_%s_%s.pir' % (name, noise, p))
    cwd = os.getcwd()
    os.chdir(PROTOSIM)
    try:
        c, meta = build72.build_protocol(5, k, noise, float(p), path=path,
                                         resonator=('global' if noise == 'SI1000' else 'module'))
    finally:
        os.chdir(cwd)
    return path, meta


if __name__ == '__main__':
    noise, p = sys.argv[1], sys.argv[2]
    name = sys.argv[3] if len(sys.argv) > 3 else 'p72b'
    over = json.loads(sys.argv[4]) if len(sys.argv) > 4 else None
    path, meta = build(noise, p, name, over)
    w = meta['written']
    print(json.dumps(dict(path=path, ntick=w['ntick'], nloc=w['nloc'], peak_qubits=w['peak_qubits'],
                          peak_qutrits=w['peak_qutrits'], qudit_ticks=w['qudit_ticks'], ndet=meta['ndet'],
                          groups=meta['groups'], column=meta['outer']['column'], ticks_orig=meta['ticks_orig'])))
    print('layers', [(L['gate'], L['r'], L['tf'], L['t0'], L['t1']) for L in meta['layers']])
    print('phases', [(q['name'], q['t0'], q['t1']) for q in meta['phases']])
    print('colz', [(x['kind'], x['gate'], x['r'], x.get('skipped', False), x.get('t0'), x['window'])
                   for x in meta.get('colz', [])])
