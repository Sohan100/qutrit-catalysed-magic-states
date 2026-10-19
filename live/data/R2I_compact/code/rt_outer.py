# Change B: real-time correction of single-gate flips.  An X error on column qubit r after its gate-1 CC layer and
# before its gate-2 CC layer flips the control of that layer in one gate only, and the final check rejects the shot
# (lambda = 2).  Every Z round that the outer code measures between the two layers of column r sees such an error on
# the two Z checks that contain the column qubit.  After each such round we add a LUT2 real-time decoder: if both
# checks of column r fire in this round (detector = this round xor the previous one), apply X to the column qubit
# (a frame update right after the measurement tick; physically an X merged into the column's idle tick, or after
# the fan-out into the copies' trailing H, before the CC layer, so the noise is unchanged).  The detectors stay as
# they are: the next round fires on the same two checks and the production decoder explains the pair with two
# events of the same logical class.
#   python3 rt_outer.py <src stem> <dst stem> [min_gap_ticks]
import sys, os, json, re, shutil
import numpy as np
src, dst = sys.argv[1], sys.argv[2]
STRADDLE = len(sys.argv) > 3 and sys.argv[3] == 'straddle'
TAG = 's' if STRADDLE else ''
lines = open(src + '.pir').read().split('\n')
pr = json.load(open(src + '.protocol.json'))
oc = json.load(open(src + '.outer.json'))
HZ = np.array(oc['HZ']); col = oc['column']; data = oc['data_ids']
# pass 1: ticks, records, CC ticks per branch bit, detectors, existing RTDEC ids
is_cx = False
tick = -1; rec = 0; rec_tick = {}; cc_ticks = {}; dets = {}; tick_end_line = {}; rt_ids = []; cc_ctrl = {}; twoq = []; hticks = {}
for i, l in enumerate(lines):
    f = l.split()
    if not f or f[0].startswith('#'):
        continue
    if f[0] == 'TICK':
        if tick >= 0:
            tick_end_line[tick] = i          # insert before this line
        tick += 1
        continue
    if f[0] in ('M', 'MX', 'TM', 'TMX'):
        for _ in f[1:]:
            rec_tick[rec] = tick; rec += 1
    elif f[0] == 'CC':
        v = list(map(int, f[1:]))
        for j in range(0, len(v), 3):
            cc_ticks.setdefault(v[j], set()).add(tick)
            cc_ctrl.setdefault(v[j], []).append((tick, v[j + 1]))
    elif f[0] == 'H':
        for x in f[1:]:
            hticks.setdefault(int(x), []).append(tick)
    elif f[0] in ('CZ', 'CX'):
        if f[0] == 'CX':
            is_cx = True
        v = list(map(int, f[1:]))
        for j in range(0, len(v), 2):
            twoq.append((tick, v[j], v[j + 1]))
    elif f[0] == 'DET':
        terms = [(int(x.split(':')[0]), int(x.split(':')[1])) for x in f[4:]]
        dets[int(f[1])] = (f[2], f[3], terms)
    elif f[0] == 'RTDEC':
        rt_ids.append(int(f[2]))
tick_end_line[tick] = len(lines)
def dtick(d):
    return max(rec_tick[r] for _, r in dets[d][2])
def form(d):
    t = dets[d][2]
    return 'L%d ' % len(t) + ' '.join('%d r%d' % (c % 2, r) for c, r in t)
nid = max(rt_ids) + 1 if rt_ids else 0
table = 'rtx_and2.lut2.json'
ins = {}   # line index -> list of new lines
added = []
for r, c in enumerate(col):
    rows = list(np.flatnonzero(HZ[:, c]))
    if len(rows) != 2:
        print('column', r, 'has', len(rows), 'Z checks: skipped'); continue
    ca = [d for d, st, k in pr['chains']['Z|%d' % rows[0]] if st == 'PASS']
    cb = [d for d, st, k in pr['chains']['Z|%d' % rows[1]] if st == 'PASS']
    ta = {dtick(d): d for d in ca}; tb = {dtick(d): d for d in cb}
    cct = sorted(cc_ticks[r])
    # split the CC ticks of branch bit r into the two gates (largest gap)
    gaps = np.diff(cct); s = int(np.argmax(gaps)) + 1
    g1_end, g2_start = cct[s - 1], cct[s]
    rounds = sorted(set(ta) & set(tb))
    # usable rounds: the previous round must also follow the gate-1 layer (an X error detected by the first round
    # after the layer may have happened before the layer, where it flips both gates alike and must stay), and the
    # round must end before the gate-2 CC layer of the column
    use = [T for k, T in enumerate(rounds) if k >= 1 and g1_end < rounds[k - 1] and T < g2_start]
    # the round before the first usable one (after the layer) enters the syndrome as well: an X error during that
    # round, after its CZ with one check and before the other, shows on one check there and on the other in the next
    # round (a straddle)
    k0 = [T for T in rounds if g1_end < T]
    pre = k0[0] if (use and k0 and k0[0] < use[0]) else None
    q = data[c]
    # copies that control the gate-2 layer of this column, and the ticks of their fan-out gates with the column
    copies = sorted({cq for t_, cq in cc_ctrl[r] if t_ >= g2_start and cq != q})
    fo = {}; fo_kind = {}
    for t_, a_, b_ in twoq:
        if g1_end < t_ < g2_start and ((a_ == q and b_ in copies) or (b_ == q and a_ in copies)):
            cp = b_ if a_ == q else a_
            fo[cp] = max(fo.get(cp, -1), t_)      # the fan-out is the last gate of the pair before the CC layer
            fo_kind[cp] = 'CX' if any(t2 == t_ and ((a2, b2) == (q, cp)) for t2, a2, b2 in twoq if False) else None
    syn = [form(ta[pre]), form(tb[pre])] if (STRADDLE and pre is not None) else []
    off = len(syn) // 2
    for j, T in enumerate(use):
        syn += [form(ta[T]), form(tb[T])]
        # an X error on the column that was present at a fan-out gate already sits on that copy too: as X once the
        # copy's trailing H (SI1000 CX = H CZ H on the target) is done by the end of tick T, as Z before it
        tg = [q]; tgz = []
        for cp in copies:
            t_cz = fo.get(cp, 10 ** 9)
            if t_cz > T:
                continue
            if is_cx:
                tg.append(cp)
            else:
                nh = sum(1 for th in hticks.get(cp, []) if t_cz < th <= T)
                (tg if nh % 2 == 1 else tgz).append(cp)
        # trigger_j = (both checks fire in round j) and not trigger_{j-1}: a corrected error makes both checks
        # fire again in the next round, which must not undo the correction
        line = 'RTDEC LUT2 %d TABLE %s TARGETS %d %s SYN %d %s' % (nid, 'rt%sx_rec%d_n%d.lut2.json' % (TAG, j + 1 + off, len(tg)), len(tg),
                                                                 ' '.join(map(str, tg)), len(syn), ' '.join(syn))
        ins.setdefault(tick_end_line[T], []).append(line)
        if tgz:
            nid += 1
            line = 'RTDEC LUT2 %d TABLE %s TARGETS %d %s SYN %d %s' % (nid, 'rt%sz_rec%d_n%d.lut2.json' % (TAG, j + 1 + off, len(tgz)), len(tgz),
                                                                     ' '.join(map(str, tgz)), len(syn), ' '.join(syn))
            ins[tick_end_line[T]].append(line)
        added.append(dict(id=nid, column=r, qubit=q, targets=tg, ztargets=tgz, tick=T, dets=[ta[T], tb[T]], order=j + 1, g1_end=g1_end, g2_start=g2_start))
        nid += 1
print('added', len(added), 'real-time decoders')
for a in added:
    print('  col %d targets X %s Z %s after tick %d (gate-1 CC ends %d, gate-2 CC starts %d) dets %s' % (a['column'], a['targets'], a['ztargets'], a['tick'], a['g1_end'], a['g2_start'], a['dets']))
out = []
sb, db = os.path.basename(src), os.path.basename(dst)
for i, l in enumerate(lines):
    if i in ins:
        out.extend(ins[i])
    if l.startswith('CATALYST ') or l.startswith('OUTER '):
        l = l.replace(sb, db)
    out.append(l)
if len(lines) in ins:
    out.extend(ins[len(lines)])
open(dst + '.pir', 'w').write('\n'.join(out))
def trigger_last(idx, m, straddle):
    # rounds 0..m-1 of the syndrome; with straddle the first round is the pre-round (never triggers itself)
    trig = False
    for j in range(m):
        a, b = (idx >> (2 * j)) & 1, (idx >> (2 * j + 1)) & 1
        if straddle and j == 0:
            trig = False
            continue
        cond = bool(a and b)
        if straddle or j >= 1:
            if j >= 1:
                pa, pb = (idx >> (2 * j - 2)) & 1, (idx >> (2 * j - 1)) & 1
                if STRADDLE and ((pa and not pb and b and not a) or (pb and not pa and a and not b)):
                    cond = True
        trig = cond and not trig
    return trig
for m in range(1, 8):
    for nt in range(1, 6):
        bits = []
        for idx in range(1 << (2 * m)):
            trig = trigger_last(idx, m, STRADDLE)
            bits.append(('1' if trig else '0') * nt)
        for kind in ('X', 'Z'):
          json.dump({"format": "protosim-LUT2-v1", "n": nt, "r": 2 * m, "dense": True, "corrects": kind,
                   "index": "little-endian base 2: bits (2j, 2j+1) = the two Z checks of the column in usable round j",
                   "note": "X on every target iff both checks fire in the last round and the previous round did not trigger",
                   "table": ''.join(bits)}, open(os.path.join(os.path.dirname(dst), 'rt%s%s_rec%d_n%d.lut2.json' % (TAG, kind.lower(), m, nt)), 'w'))
for ext in ('catalyst.json', 'outer.json'):
    shutil.copyfile(src + '.' + ext, dst + '.' + ext)
for ext in ('meta.json', 'protocol.json'):
    d = json.load(open(src + '.' + ext))
    tgt = d['meta']['protocol'] if ext == 'meta.json' else d
    tgt.setdefault('knobs', {})['rt_outer_x'] = True
    tgt['rt_outer_x'] = added
    json.dump(d, open(dst + '.' + ext, 'w'))
