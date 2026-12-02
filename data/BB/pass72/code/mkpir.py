"""Build the native [[72,12,6]] pass PIRs (data/BB/pass72/pir/p72_<noise>_<p>.pir and side files).

    python mkpir.py <noise> <p> [name] [knob overrides as JSON]

Knobs, as follows:
  * common: the set-2a pass (root/home/claude/work/protosim/runs/pir/s2qj_*): jit copies, the qr19 Steane catalyst
    in detect mode with merged rounds and soft preparation, a Z-check cycle before the final check, tight bracketing,
    full outer preparation rounds, no strict post-selection on outer detectors (they are decoded), with the outer
    code replaced by [[72,12,6]] (logical 0 of logicals_72.json, depth-7 schedule, column order chosen so that the
    fewest X checks straddle the half column);
  * catalyst cadence: one Steane round after every layer (cat_every 1, single rounds).  A catalyst Pauli present
    while several layers act becomes E^(+-1) by the parity of their controls, and a second fault E^-1 after them
    cancels it in one parity class only: the catalyst rule keeps that class and the column is projected on that
    parity (a Zbar measurement, F = 1/2, when the window spans a whole gate).  With a check after every layer the
    error is flagged in the five interior rounds of a gate, so this class needs six faults (code/exp_halfcancel.py
    shows two faults suffice with one check point per gate);
  * outer cadence: one full round between the gates (fmid:1) and one round after the third layer of each gate that
    also measures the non-straddling X checks (zevery:3, as the current surface design);
  * SD6 copies: seq:7 controls (groups of 3 qutrits, shorter layers), fresh copies per layer with post-selected
    flags (strip unfan, as the current SD6 design s8f) and ancilla resets as late as possible;
  * SI1000 copies: seq:3 controls, one pool per layer, reset as late as possible and flagged in the next tick that
    already holds a qubit measurement (unfan:reuse with copy_flags 'early', as s10q shares measurement ticks), and
    the global resonator rule of the final boards (R9V).
Screening that led to these knobs: code/varcmp.py, logs/screen_*.log.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PASS72 = os.path.normpath(os.path.join(HERE, '..'))
PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTOSIM)
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

KNOBS = dict(control='seq:3', blocks='jit', strip='unfan:reuse', outer_ec='fmid:1,zevery:3',
             catalyst='qr19_steane', cat_mode='detect', outer='bb72:0', prep_rounds=2, post_rounds=0,
             final_rounds=0, cat_prep_cycles=2, last_ec=True, seed=0, outer_ps=False, prep_full=True,
             cat_ps='prep', flag_ps=False, cat_abs=True, cat_every=1, cat_end='z', npool=6, steane_merge=True,
             cat_prep_soft=True, cat_double=False, pipe=True, tight=True, zevery_full=True, zskip_end=True,
             early_fo=False, copy_flags=True, col_perm=[0, 1, 4, 2, 3, 5], alap_resets=True)
NOISE_KNOBS = {
    'SD6': dict(control='seq:7', strip='unfan', npool_unfan=6, flag_ps=True, copy_flags=False, npool=None),
    'SI1000': dict(strip='unfan:reuse', npool=12, copy_flags='early'),
}


CODES = os.path.join(HERE, 'codes')


def patch_codes():
    """protosim's codetools.load_code looks for the Steane catalysts in thresh/codes/codes.json, which is not on this
    cluster.  We serve qr_19_1_6 from code/codes/qr_19_1_6.json, a verbatim copy of the entry stored with the set-2a
    PIRs (runs/pir/s2qj_SD6_0.001.catalyst.json), and leave every other lookup unchanged."""
    from gadgets import catalyst as _cat
    if getattr(_cat, '_p72_patched', False):
        return
    orig = _cat.load_code

    def load_code(name, path=None):
        try:
            return orig(name, path)
        except KeyError:
            fp = os.path.join(CODES, name + '.json')
            if not os.path.exists(fp):
                raise
            lst = json.load(open(fp))
            d = dict(lst[0] if isinstance(lst, list) else lst)
            d['_path'] = fp
            return d
    _cat.load_code = load_code
    _cat._p72_patched = True


def build(noise, p, name='p72', over=None, outdir=None):
    patch_codes()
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
        c, meta = build72.build_protocol(4, k, noise, float(p), path=path,
                                         resonator=('global' if noise == 'SI1000' else 'module'))
    finally:
        os.chdir(cwd)
    return path, meta


if __name__ == '__main__':
    noise, p = sys.argv[1], sys.argv[2]
    name = sys.argv[3] if len(sys.argv) > 3 else 'p72'
    over = json.loads(sys.argv[4]) if len(sys.argv) > 4 else None
    path, meta = build(noise, p, name, over)
    w = meta['written']
    print(json.dumps(dict(path=path, ntick=w['ntick'], nloc=w['nloc'], peak_qubits=w['peak_qubits'],
                          peak_qutrits=w['peak_qutrits'], qudit_ticks=w['qudit_ticks'], ndet=meta['ndet'],
                          groups=meta['groups'], column=meta['outer']['column'])))
    print('layers', [(L['gate'], L['r'], L['t0'], L['t1'], L.get('tf')) for L in meta['layers']])
    print('phases', [(q['name'], q['t0'], q['t1']) for q in meta['phases']])
