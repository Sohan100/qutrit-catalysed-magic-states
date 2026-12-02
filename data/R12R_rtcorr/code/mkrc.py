"""R12R: real-time catalyst correction (RC) of Z-type catalyst errors at the pass cycles.

    python3 mkrc.py <in.pir> <out.pir> <ticks, e.g. 49,72,92,116,139> [mode A|B] [id0 950]

After the measurement tick T of each listed pass cycle, an RTDEC LUT3 (qsurf Z table, the 4 X-check records of that
cycle with the negated sign, as PC) corrects the catalyst data; mode B adds REQ (the same X-check values as the
previous pass cycle, i.e. a confirmed persistent error).  The physical correction is one-qutrit gate on every
catalyst data qutrit in tick T+1 (written as TI; the data are idle there, so the noise lines do not change: SD6 and
SI1000 give a one-qutrit gate the idle rate).  Side files are copied (same stem, the PIR refers to them by name)."""
import sys, os, glob, shutil, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.softcat import parse_pir_records

src, dst = sys.argv[1], sys.argv[2]
# ticks: comma list of T or T:mode (mode A immediate, B confirmed (REQ equal to the previous pass cycle), U undo
# (REQ r_T + r_prev = 0: only removes the error a mode-A correction wrote from a measurement error))
spec = [x.split(':') for x in sys.argv[3].split(',')]
mode0 = sys.argv[4] if len(sys.argv) > 4 else 'A'
ticks = [int(x[0]) for x in spec]
modes = [x[1] if len(x) > 1 else mode0 for x in spec]
id0 = int(sys.argv[5]) if len(sys.argv) > 5 else 950
LUT = os.environ.get('RC_LUT', '@QCAT_ROOT@/root/home/claude/work/protosim/gadgets/luts/qsurf_3x3_Z.json')
ORDER = [(0, 1, 3, 4), (2, 5), (3, 6), (4, 5, 7, 8)]
recs, cat_data, dets = parse_pir_records(src)
xrec = {}
for r, (tk, op, k, q, link) in recs.items():
    if link is not None and link[0] == 'X':
        xrec.setdefault(tk, {})[tuple(link[1])] = r
pass_ticks = sorted(t for t in xrec if len(xrec[t]) == 4)
lines = open(src).read().split('\n')
# tick index of every line
tick_of = []
t = -1
for L in lines:
    if L.startswith('TICK'):
        t += 1
    tick_of.append(t)
last_line = {}
first_line = {}
for i, tt in enumerate(tick_of):
    last_line[tt] = i
    first_line.setdefault(tt, i)
# data qutrits must be idle at T+1
data = set(cat_data)
ins = {}
for j, T in enumerate(ticks):
    mode = modes[j]
    if T not in xrec or len(xrec[T]) != 4:
        raise SystemExit('tick %d is not a pass cycle with 4 X-check records (pass ticks %s)' % (T, pass_ticks))
    r = [xrec[T][o] for o in ORDER]
    line = 'RTDEC LUT3 %d TABLE %s TARGETS 9 %s SYN 4 %s' % (
        id0 + j, LUT, ' '.join(map(str, cat_data)), ' '.join('L1 2 r%d' % x for x in r))
    if mode in ('B', 'U'):
        prev = [p for p in pass_ticks if p < T]
        if not prev:
            raise SystemExit('mode %s needs a previous pass cycle before tick %d' % (mode, T))
        rp = [xrec[prev[-1]][o] for o in ORDER]
        cb = 2 if mode == 'B' else 1
        line += ' REQ 4 ' + ' '.join('L2 1 r%d %d r%d' % (a, cb, b) for a, b in zip(r, rp))
    for i in range(first_line[T + 1], last_line[T + 1] + 1):
        tok = lines[i].split()
        if tok and tok[0][0] == 'T' and tok[0] not in ('TICK', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR'):
            if data & set(int(x) for x in tok[1:]):
                raise SystemExit('catalyst data not idle at tick %d: %s' % (T + 1, lines[i][:80]))
        if tok and tok[0] in ('CC', 'HDEP2'):
            xs = [int(x) for x in tok[2 if tok[0] == 'HDEP2' else 1:]]
            if tok[0] == 'CC' and data & set(xs[2::3]):
                raise SystemExit('CC on catalyst data at tick %d' % (T + 1))
    ins[last_line[T]] = ['# R12R RC%s: Z-type catalyst correction from the X checks of pass cycle t%d, applied in t%d'
                         % (mode, T, T + 1), line]
    ins[first_line[T + 1]] = ins.get(first_line[T + 1], []) + ['TI ' + ' '.join(map(str, cat_data))]
out = []
for i, L in enumerate(lines):
    out.append(L)
    if i in ins and not L.startswith('TICK'):
        out.extend(x for x in ins[i] if not x.startswith('TI '))
    if i in ins and L.startswith('TICK'):
        out.extend(x for x in ins[i] if x.startswith('TI '))
open(dst, 'w').write('\n'.join(out))
sd, dd = os.path.dirname(os.path.abspath(src)), os.path.dirname(os.path.abspath(dst))
for f in glob.glob(os.path.join(sd, '*.json')):
    if os.path.basename(f).startswith(os.path.basename(src)[:-4]) or os.path.basename(f).startswith('rt'):
        shutil.copy(f, dd)
print('RC at ticks %s modes %s (pass cycles %s), ids %d..%d' % (ticks, modes, pass_ticks, id0, id0 + len(ticks) - 1))
