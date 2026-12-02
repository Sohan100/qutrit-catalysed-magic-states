"""R12R2: s8f (R8C3 knobs) with SD6 noise at p, rx growth LUTs, PI (retagPI), PC (RTDEC 900 after the gauge fix), and
RC-2 (mkrc.py at the pass slots).  Writes pir/<base>_<p>/ for s8fP2I and s8fP2IR2.   python3 mks8f.py <p> [check 0.0005]"""
import sys, json, os, subprocess, hashlib
ROOT = '@QCAT_ROOT@/root/home/claude/work/protosim'; R = '@QCAT_ROOT@/data/R12R_rtcorr'; Y = '@QCAT_ROOT@/data/R11Y_yield'
sys.path.insert(0, ROOT); sys.path.insert(0, '@QCAT_ROOT@/data/R8S_sd6/code')
sys.dont_write_bytecode = True
import build8
p = sys.argv[1]
k = json.load(open('@QCAT_ROOT@/data/R8C_confirm/pir/s8f_SD6_0.0005.protocol.json'))['knobs']
os.chdir(ROOT)
b = '%s/pir/build/s8f_SD6_%s' % (R, p)
c, meta = build8.build_protocol(3, k, 'SD6', float(p), path=b + '.pir')
print('built', b, meta['written']['ntick'], meta['written']['nloc'])
if p == '0.0005':
    h = lambda f: hashlib.md5(open(f, 'rb').read()).hexdigest()
    print('md5 equal to R8C3 s8f 5e-4:', h(b + '.pir') == h('@QCAT_ROOT@/data/R8C_confirm/pir/s8f_SD6_0.0005.pir'))
for name in ('s8fP2I_%s' % p,):
    od = '%s/pir/%s' % (R, name); os.makedirs(od, exist_ok=True)
    dst = '%s/s8frx_SD6_%s' % (od, p)
    subprocess.check_call(['python3', '@QCAT_ROOT@/data/R2I_compact/code/rt_outer.py', b, dst], stdout=subprocess.DEVNULL)
    subprocess.check_call(['python3', Y + '/code/retagPI.py', dst + '.pir'])
    from post.softcat import parse_pir_records
    recs, cat_data, dets = parse_pir_records(dst + '.pir')
    xrec = {}
    for r, (tk, op, kk, q, link) in recs.items():
        if link is not None and link[0] == 'X':
            xrec.setdefault(tk, {})[tuple(link[1])] = r
    cyc = sorted(t for t in xrec if len(xrec[t]) == 4)
    ORDER = [(0, 1, 3, 4), (2, 5), (3, 6), (4, 5, 7, 8)]
    c1 = [xrec[cyc[0]][o] for o in ORDER]; c2 = [xrec[cyc[1]][o] for o in ORDER]
    pc = ('RTDEC LUT3 900 TABLE @QCAT_ROOT@/root/home/claude/work/protosim/gadgets/luts/qsurf_3x3_Z.json TARGETS 9 0 1 2 3 4 5 6 7 8 SYN 4 '
          + ' '.join('L1 2 r%d' % x for x in c2) + ' REQ 4 ' + ' '.join('L2 1 r%d 2 r%d' % (a, bb) for a, bb in zip(c2, c1)))
    L = open(dst + '.pir').read().split('\n')
    i = [j for j, l in enumerate(L) if l.startswith('RTDEC LUT3 0 ')]
    assert len(i) == 1
    L.insert(i[0] + 1, pc)
    open(dst + '.pir', 'w').write('\n'.join(L))
    print(name, 'cycles', cyc)
    od2 = '%s/pir/s8fP2IR2_%s' % (R, p); os.makedirs(od2, exist_ok=True)
    env = dict(os.environ, RC_LUT=R + '/luts/qsurf_3x3_Z_two.json')
    subprocess.check_call(['python3', R + '/code/mkrc.py', dst + '.pir', '%s/s8frx_SD6_%s.pir' % (od2, p), ','.join(map(str, cyc[2:7])), 'A', '950'], env=env)
