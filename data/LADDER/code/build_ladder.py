"""Ladder circuits: the final pass designs (s8f for SD6, s10q for SI1000) with the outer code and the catalyst swapped.

    python3 build_ladder.py <SD6|SI1000> <p> <outer RxC> <catalyst dXxdZ> [--out DIR] [--name NAME] [--knob k=v ...]

Knobs are those of the final circuits (R12R pir/s8fP2IRA for SD6, R11Y pir/s10qP2 for SI1000) with 'outer' and
'catalyst' replaced. Then rt_outer.py adds the real-time single-gate-flip correction, as in build_sweep.py. We add no
PC, PI, RC, PIG0 or SF0: the ladder is the plain pass ('plain' family), so every rung is built by the same rule.
Output: DIR/<name>_<noise>_<p>.pir plus side files. Default DIR is data/LADDER/pir/<name>, default name
o<R>c<dX><dZ>.
"""
import json, os, subprocess, sys

BASE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
ROOT = BASE + '/root/home/claude/work/protosim'
D = BASE + '/data'
PY = BASE + '/venv/bin/python3'
KNOBS = {'SD6': D + '/R12R_rtcorr/pir/s8fP2IRA/s8frx_SD6_0.0005.protocol.json',
         'SI1000': D + '/R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.protocol.json'}


def fix_groups(mod, groups):
    """Replace the catalyst's seq:m groups by a given partition (checked by the builder's own assert)."""
    if groups is not None:
        mod.Catalyst.groups = lambda self, m, seed=0: [list(g) for g in groups]


def build(noise, p, outer, cat, out=None, name=None, extra=None, groups=None):
    k = json.load(open(KNOBS[noise]))['knobs']
    k.pop('rt_outer_x', None)
    k['outer'] = 'surface:' + outer
    k['catalyst'] = 'qsurf:%s:%s' % tuple(cat.split('x'))
    for kv in extra or []:
        a, b = kv.split('=', 1)
        k[a] = json.loads(b)
    name = name or 'o%sc%s' % (outer.split('x')[0], cat.replace('x', ''))
    out = out or '%s/LADDER/pir/%s' % (D, name)
    os.makedirs(out + '/build', exist_ok=True)
    os.chdir(ROOT)
    sys.dont_write_bytecode = True
    sys.path.insert(0, ROOT)
    if noise == 'SD6':
        sys.path.insert(0, D + '/R8S_sd6/code')
        import build8
        fix_groups(build8, groups)
        b = '%s/build/%s_SD6_%s' % (out, name, p)
        build8.build_protocol(3, k, 'SD6', float(p), path=b + '.pir')
    else:
        sys.path.insert(0, D + '/R10A_si1000g/code'); sys.path.insert(1, D + '/R8S_sd6/code')
        import build10
        fix_groups(build10, groups)
        b = '%s/build/%s_SI1000_%s' % (out, name, p)
        build10.build_protocol(3, k, 'SI1000', float(p), path=b + '.pir', resonator='global')
    dst = '%s/%s_%s_%s' % (out, name, noise, p)
    subprocess.check_call([PY, D + '/R2I_compact/code/rt_outer.py', b, dst], cwd=ROOT, stdout=subprocess.DEVNULL)
    pr = json.load(open(dst + '.protocol.json'))
    print('%s %s p=%s: %s, w=%d, n2=%d, groups %s, qubits %s, qutrits %s, ticks %s' % (
        name, noise, p, dst, pr['outer']['w'], pr['catalyst']['n2'], pr['groups'], pr['nqubits_alloc'],
        pr['nqutrits_alloc'], pr['ticks_orig']))
    return dst


if __name__ == '__main__':
    a = sys.argv[1:]
    extra = []
    while '--knob' in a:
        i = a.index('--knob'); extra.append(a[i + 1]); del a[i:i + 2]
    out = name = groups = None
    if '--groups' in a:
        i = a.index('--groups'); groups = json.loads(a[i + 1]); del a[i:i + 2]
    if '--out' in a:
        i = a.index('--out'); out = a[i + 1]; del a[i:i + 2]
    if '--name' in a:
        i = a.index('--name'); name = a[i + 1]; del a[i:i + 2]
    build(a[0], a[1], a[2], a[3], out, name, extra, groups)
