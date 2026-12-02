"""R12R2: s10q (R10A knobs) built with SD6 noise, rx growth LUTs (rt_outer.py), PC (RTDEC 900 after the gauge fix, as
R11Y's s10qP2), and optionally RC-2 (mkrc.py at the pass slots).  python3 mks10sd6.py <p> <out dir name>"""
import sys, json, os, subprocess, re
ROOT = '@QCAT_ROOT@/root/home/claude/work/protosim'; R = '@QCAT_ROOT@/data/R12R_rtcorr'
sys.path.insert(0, ROOT); sys.path.insert(0, '@QCAT_ROOT@/data/R10A_si1000g/code'); sys.path.insert(1, '@QCAT_ROOT@/data/R8S_sd6/code')
sys.dont_write_bytecode = True
import build10
p = sys.argv[1]; name = sys.argv[2]
k = json.load(open('@QCAT_ROOT@/data/R10A_si1000g/pir/s10qc_SI1000_0.001.protocol.json'))['knobs']
os.chdir(ROOT)
b = '%s/pir/build/s10q_SD6_%s' % (R, p)
c, meta = build10.build_protocol(3, k, 'SD6', float(p), path=b + '.pir', resonator='global')
w = meta['written']; print('built', b, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
od = '%s/pir/%s' % (R, name); os.makedirs(od, exist_ok=True)
dst = '%s/s10qrx_SD6_%s' % (od, p)
subprocess.check_call(['python3', '@QCAT_ROOT@/data/R2I_compact/code/rt_outer.py', b, dst])
# PC line after the gauge fix (RTDEC LUT3 0), X-check records of the two preparation cycles (first two 4-record cycles)
sys.path.insert(0, R + '/code')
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
assert len(i) == 1, i
L.insert(i[0] + 1, pc)
open(dst + '.pir', 'w').write('\n'.join(L))
print('cycles with 4 X-check records', cyc, 'PC after line', i[0] + 1)
print(pc)
