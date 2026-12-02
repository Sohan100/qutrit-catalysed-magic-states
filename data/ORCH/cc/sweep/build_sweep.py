"""Circuits of the final design families at any p, built the way the final circuits were.

    python3 build_sweep.py <SD6|SI1000> <p> [--stem STEM] [--out DIR]
    python3 build_sweep.py verify            rebuild the four final circuits and compare every file byte for byte

SD6, knobs of R12R pir/s8fP2IRA (the same in pir/s8fP2I_0.001):
  build8 s8f at p -> rt_outer.py (rx growth LUTs) -> retagPI.py (PI) -> PC (RTDEC 900 after the gauge fix)
    = family sd6P, the 1e-3 design (PIG0 + PC + SF0 at board time)
  -> mkrc.py, full Z table, mode A at the first four pass cycles, mode U at the fifth
    = family sd6RA, the 5e-4 design (RC-A, one-check cap at board time)
SI1000, knobs of R11Y pir/s10qP2 (the same in R12R pir/s10qR25):
  build10 s10q at p, global resonator rule -> rt_outer.py -> PC
    = family siP, the 1e-3 design (PC + SF0)
  -> mkrc.py, two-check Z table (R12R luts/qsurf_3x3_Z_two.json), mode A at all five pass cycles
    = family siR2, the 5e-4 design (PC + RC-2 + SF0)
The steps follow R12R's mks8f.py and mks10sd6.py and R8C's mk10c.py. Outputs go to data/ORCH/cc/sweep/pir (or --out),
so no final circuit is touched. The circuits refer to their side files by stem, so a byte-for-byte check needs the
original stem (s8frx for SD6, s10qcrx for siP at 1e-3, s10qrx for siR2 at 5e-4).
"""
import glob, hashlib, json, os, shutil, subprocess, sys

BASE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
ROOT = BASE + '/root/home/claude/work/protosim'
D = BASE + '/data'
R = D + '/R12R_rtcorr'
OUT = D + '/ORCH/cc/sweep/pir'
PY = BASE + '/venv/bin/python3'
ORDER = [(0, 1, 3, 4), (2, 5), (3, 6), (4, 5, 7, 8)]
KNOBS = {'SD6': R + '/pir/s8fP2IRA/s8frx_SD6_0.0005.protocol.json',
         'SI1000': D + '/R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.protocol.json'}
ADDED_LATER = ('rt_outer_x',)   # knobs that rt_outer.py writes, not inputs of the builders


def run(args, env=None):
    subprocess.check_call(args, cwd=ROOT, env=env, stdout=subprocess.DEVNULL)


def pass_cycles(pir):
    sys.path.insert(0, ROOT)
    from post.softcat import parse_pir_records
    recs, cat_data, dets = parse_pir_records(pir)
    xrec = {}
    for r, (tk, op, kk, q, link) in recs.items():
        if link is not None and link[0] == 'X':
            xrec.setdefault(tk, {})[tuple(link[1])] = r
    return xrec, sorted(t for t in xrec if len(xrec[t]) == 4)


def add_pc(pir):
    """PC: RTDEC LUT3 900 after the gauge fix (RTDEC LUT3 0), from the X checks of the two preparation cycles."""
    xrec, cyc = pass_cycles(pir)
    c1 = [xrec[cyc[0]][o] for o in ORDER]
    c2 = [xrec[cyc[1]][o] for o in ORDER]
    pc = ('RTDEC LUT3 900 TABLE %s/gadgets/luts/qsurf_3x3_Z.json TARGETS 9 0 1 2 3 4 5 6 7 8 SYN 4 ' % ROOT
          + ' '.join('L1 2 r%d' % x for x in c2) + ' REQ 4 ' + ' '.join('L2 1 r%d 2 r%d' % (a, b) for a, b in zip(c2, c1)))
    L = open(pir).read().split('\n')
    i = [j for j, line in enumerate(L) if line.startswith('RTDEC LUT3 0 ')]
    assert len(i) == 1, i
    L.insert(i[0] + 1, pc)
    open(pir, 'w').write('\n'.join(L))
    return cyc


def build(noise, p, stem=None, out=OUT):
    k = json.load(open(KNOBS[noise]))['knobs']
    k = {a: b for a, b in k.items() if a not in ADDED_LATER}
    os.makedirs(out + '/build', exist_ok=True)
    os.chdir(ROOT)
    sys.dont_write_bytecode = True
    if noise == 'SD6':
        sys.path.insert(0, ROOT); sys.path.insert(0, D + '/R8S_sd6/code')
        import build8
        b = '%s/build/s8f_SD6_%s' % (out, p)
        build8.build_protocol(3, k, 'SD6', float(p), path=b + '.pir')
        stem = stem or 's8frx'
        fam0, fam1 = 'sd6P', 'sd6RA'
    else:
        sys.path.insert(0, ROOT); sys.path.insert(0, D + '/R10A_si1000g/code'); sys.path.insert(1, D + '/R8S_sd6/code')
        import build10
        b = '%s/build/s10q_SI1000_%s' % (out, p)
        build10.build_protocol(3, k, 'SI1000', float(p), path=b + '.pir', resonator='global')
        stem = stem or 's10qrx'
        fam0, fam1 = 'siP', 'siR2'
    od = '%s/%s_%s' % (out, fam0, p)
    os.makedirs(od, exist_ok=True)
    dst = '%s/%s_%s_%s' % (od, stem, noise, p)
    run([PY, D + '/R2I_compact/code/rt_outer.py', b, dst])
    if noise == 'SD6':
        run([PY, D + '/R11Y_yield/code/retagPI.py', dst + '.pir'])
    cyc = add_pc(dst + '.pir')
    od1 = '%s/%s_%s' % (out, fam1, p)
    os.makedirs(od1, exist_ok=True)
    env = dict(os.environ)
    if noise == 'SD6':
        ticks = ','.join(map(str, cyc[2:6])) + ',%d:U' % cyc[6]
    else:
        ticks = ','.join(map(str, cyc[2:7]))
        env['RC_LUT'] = R + '/luts/qsurf_3x3_Z_two.json'
    run([PY, R + '/code/mkrc.py', dst + '.pir', '%s/%s_%s_%s.pir' % (od1, stem, noise, p), ticks, 'A', '950'], env=env)
    print('%s p=%s: %s (%s) and %s (%s), pass cycles %s' % (noise, p, fam0, od, fam1, od1, cyc))
    return od, od1


def content(f):
    """What the engine and decoders read: a circuit without its comment lines, a protocol.json without the build path
    it records, every other file byte for byte. (R11Y's s10qP2 carries one hand-written comment above its PC line.)"""
    if f.endswith('.pir'):
        return '\n'.join(line for line in open(f).read().split('\n') if not line.startswith('#'))
    if f.endswith('.protocol.json'):
        j = json.load(open(f))
        j.get('written', {}).pop('path', None)
        return json.dumps(j, sort_keys=True)
    return hashlib.md5(open(f, 'rb').read()).hexdigest()


def compare(new_dir, ref_dir):
    ref = sorted(f for f in os.listdir(ref_dir) if not f.endswith('.log'))
    bad = [f for f in ref if not os.path.exists(os.path.join(new_dir, f))
           or content(os.path.join(new_dir, f)) != content(os.path.join(ref_dir, f))]
    extra = sorted(set(os.listdir(new_dir)) - set(ref))
    return len(ref), bad, extra


def verify():
    out = D + '/ORCH/cc/sweep/verify'
    if os.path.exists(out):
        sys.exit('%s exists; move it aside first' % out)
    cases = [('SD6', '0.001', 's8frx', 0, R + '/pir/s8fP2I_0.001'),
             ('SD6', '0.0005', 's8frx', 1, R + '/pir/s8fP2IRA'),
             ('SI1000', '0.001', 's10qcrx', 0, D + '/R11Y_yield/pir/s10qP2'),
             ('SI1000', '0.0005', 's10qrx', 1, R + '/pir/s10qR25')]
    ok = True
    for noise, p, stem, which, ref in cases:
        # each case in its own process: build8 and build10 share module names
        subprocess.check_call([PY, os.path.abspath(__file__), noise, p, '--stem', stem, '--out', out + '/' + noise + p])
        fam = {'SD6': ('sd6P', 'sd6RA'), 'SI1000': ('siP', 'siR2')}[noise][which]
        n, bad, extra = compare('%s/%s%s/%s_%s' % (out, noise, p, fam, p), ref)
        ok = ok and not bad
        print('verify %-6s %-6s %-5s vs %s: %d files, %s%s' % (noise, p, fam, ref.split('/data/')[1], n,
              'all identical' if not bad else 'DIFFERENT: ' + ', '.join(bad[:5]), (' (extra here: %s)' % ', '.join(extra[:5])) if extra else ''))
    print('VERIFY', 'PASSED' if ok else 'FAILED')
    sys.exit(0 if ok else 1)


def main():
    if sys.argv[1] == 'verify':
        verify()
    noise, p = sys.argv[1], sys.argv[2]
    a = sys.argv[3:]
    stem = a[a.index('--stem') + 1] if '--stem' in a else None
    out = a[a.index('--out') + 1] if '--out' in a else OUT
    build(noise, p, stem, out)


if __name__ == '__main__':
    main()
