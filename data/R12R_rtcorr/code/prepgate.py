"""R12R2: SD6 s8f-family preparation rules on PI runs (CPI detectors, abort=0 engine), generalising R11Y's pclite.py.
  PCL  keep a prep-fired row only for the PC pattern (cycle-1 X-check dets fired, no cycle-2 comparison fired)
  PIG  PI with the Z guard: keep a prep-fired row unless a Z-check comparison between the two preparation cycles fired
  PI   keep every prep-fired row
  PIG0 PIG plus Z-change-only rows whose later catalyst detectors are all silent
Flagged rows stay out (SF0 rows are added by mkhistF_cap.py; they have silent CPI detectors by definition).
RC runs: <tag>.rcest.npz (code/rcest.py) adds est_cat to the pass key and caps the growth score, as rchist.py.
    python3 prepgate.py <rule> <out hist.json> <run dir> <pir> [stem filter substring]"""
import sys, os, json, glob, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code'); sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code/stack10')
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
import sb
import r2i_table as T
from post.soft import pir_det_tags
rule, outf, W, pir = sys.argv[1:5]
filt = sys.argv[5] if len(sys.argv) > 5 else ''
tags = pir_det_tags(pir)
cpi = set(j for j, t in tags.items() if 'CPI' in t)
cpiZ = set(j for j in cpi if 'ZS' in tags[j])
catall = set(j for j, t in tags.items() if 'CAT' in t) - cpi
first = sorted(cpi)[:4]          # cycle-1 X-check detectors (deterministic for |+>)
PCX = set(first); PCC = cpi - PCX
assert all('XS' in tags[j] for j in PCX), 'unexpected CPI layout'
GUARD = os.environ.get('GUARD', '')
if GUARD == 'mix':   # R12R2 mixed guard: an RC row is rejected when a catalyst Z-check det fires from 3 ticks before an
    # RC slot to the next pass cycle (an X-type error next to the corrected Z error); code/mixguard.py
    from post.softcat import parse_pir_records
    _recs, _cd, _dets = parse_pir_records(pir)
    _rtick = {r: v[0] for r, v in _recs.items()}
    _tk = -1; _rct = {}
    for _l in open(pir):
        if _l.startswith('TICK'):
            _tk += 1
        elif _l.startswith('RTDEC LUT3') and int(_l.split()[2]) >= 950:
            _rct[int(_l.split()[2])] = _tk
    _xs = sorted(set(v[0] for r, v in _recs.items() if v[4] is not None and v[4][0] == 'X'))
    _zt = {}
    for _l in open(pir):
        _t = _l.split()
        if _t and _t[0] == 'DET' and 'CAT' in _t[2] and 'ZS' in _t[2]:
            _zt[int(_t[1])] = max(_rtick[int(x.split(':')[1])] for x in _t[4:] if ':' in x)
def mix_risky(d):
    if GUARD != 'mix' or 'rt' not in d:
        return False
    zf = [_zt[j] for j in d.get('det', []) if j in _zt]
    for i, v in d['rt']:
        if i < 950 or not v:
            continue
        T0 = _rct[i]; nx = [x for x in _xs if x > T0]; T1 = nx[0] if nx else 10 ** 9
        if any(T0 - 3 <= z <= T1 for z in zf):
            return True
    return False
nguard = 0
ONECAP = float(os.environ.get('ONECAP_DB', '0') or 0)   # R12R2: cap (dB) of rows with an RC correction on a one-check qutrit
ONEQ = {0, 1, 2, 6, 7, 8}
ncap = 0
bins = {'pass:C': {}, 'grow:ZM+C': {}}
N = 0; V = 0.0; npa = 0; nrej = 0; nkeep = 0; used = []
pat = {}
for g in sorted(glob.glob(W.rstrip('/') + 'f/*.r2iG.npz')):
    st = os.path.basename(g)[:-len('.r2iG.npz')]
    if filt and filt not in st:
        continue
    if os.environ.get('STEMS') and st not in os.environ['STEMS'].split(','):
        continue
    tag = os.path.join(W, st)
    if not (os.path.exists(tag + '.jsonl') or os.path.exists(tag + '.jsonl.gz')):
        continue
    r = T.load_chunk({'tag': tag, 'out': g[:-len('.r2iG.npz')]}, 'SD6')
    if 'pass_rec' not in r or 'grow_prod' not in r or 'grow_rec' not in r:
        continue
    rf = tag + '.rcest.npz'
    if os.path.exists(rf):
        e = np.load(rf)['est']
        assert len(e) == len(r['pass_prod']['key'])
        r['pass_prod']['key'] = r['pass_prod']['key'] + e
        gc = np.where(e > 0, -10.0 * np.log10(np.maximum(e, 1e-300)), 999.0)
        for a in ('k0', 'k1'):
            r['grow_prod'][a] = np.minimum(r['grow_prod'][a], gc)
    rej = []; one = []
    fh = gzip.open(tag + '.jsonl.gz', 'rt') if os.path.exists(tag + '.jsonl.gz') else open(tag + '.jsonl')
    pos = -1
    for l in fh:
        if '"st": "aborted"' in l or '"st":"aborted"' in l:
            continue          # rcfilter's real-time aborts: the decoders' row index skips them
        pos += 1
        if '"det"' not in l:
            continue
        d = json.loads(l)
        if ONECAP and any(i >= 950 and any(v // 3 in ONEQ for v in vs) for i, vs in d.get('rt', [])):
            one.append(pos)
        if GUARD and mix_risky(d):
            rej.append(pos); nguard += 1
            continue
        f = set(d.get('det', [])) & cpi
        if not f:
            continue
        if rule == 'PCL':
            bad = not ((f <= PCX) and not (f & PCC))
        elif rule == 'PIG':
            bad = bool(f & cpiZ)
        elif rule == 'PI':
            bad = False
        elif rule == 'PIG0':   # PIG, plus Z-change rows whose later catalyst detectors are all silent (no X-type prep det)
            bad = bool(f & cpiZ) and not ((f <= cpiZ) and not (set(d.get('det', [])) & catall))
        else:
            raise SystemExit('rule?')
        k = ('Z' if f & cpiZ else '') + ('X1' if f & PCX else '') + ('X2' if f & (PCC - cpiZ) else '')
        pat[k] = pat.get(k, 0) + 1
        if bad:
            rej.append(pos)
        else:
            nkeep += 1
    fh.close()
    rej = np.array(rej, dtype=np.int64); nrej += len(rej)
    if ONECAP and one:
        mo = np.isin(r['idx_ok'], np.array(one, dtype=np.int64)); ncap += int(mo.sum())
        r['grow_prod']['k1'] = np.where(mo, np.minimum(r['grow_prod']['k1'], ONECAP), r['grow_prod']['k1'])
        r['pass_prod']['key'] = np.where(mo, np.maximum(r['pass_prod']['key'], 10 ** (-ONECAP / 10)), r['pass_prod']['key'])
    ko = ~np.isin(r['idx_ok'], rej); kr = ~np.isin(r['pass_rec']['idx'], rej)
    sb.add_shots(bins['pass:C'], r['pass_prod']['key'][ko], r['pass_prod']['bad'][ko], True)
    sb.add_shots(bins['pass:C'], r['pass_rec']['key'][kr], r['pass_rec']['bad'][kr], True)
    sb.add_shots(bins['grow:ZM+C'], -r['grow_prod']['k1'][ko], r['grow_prod']['bad1'][ko], False)
    sb.add_shots(bins['grow:ZM+C'], -r['grow_rec']['k1'][kr], r['grow_rec']['bad1'][kr], False)
    N += r['n_total']; npa += int(ko.sum() + kr.sum())
    V += r['n_total'] * r['vol']['V_attempt_full']
    used.append(st)
QR = 2282.5 * 241 / 449.0
res = dict(noise='SD6', D=11, W=sb.W, n_chunks=len(used), chunks=used, n_total=N, n_cprep=nrej - nguard, arms={},
           r11y=dict(rule=rule, prep_rows_kept=nkeep, prep_rows_aborted=nrej, patterns=pat, guard=GUARD, guarded=nguard, onecap=ONECAP, capped=ncap))
for a, gr in (('pass:C', False), ('grow:ZM+C', True)):
    VV = V + (QR * npa if gr else 0.0)
    res['arms'][a] = dict(n_acc=int(sum(v[0] for v in bins[a].values())),
                          bins=[[int(b), int(v[0]), int(v[1]), float(v[2])] for b, v in sorted(bins[a].items())],
                          V=VV, VR=VV - 0.0, logscale=not gr)
json.dump(res, open(outf, 'w'))
print(rule, 'onecap', ONECAP, ncap, 'guard', GUARD, nguard, 'chunks', len(used), 'attempts', N, 'prep rows kept', nkeep, 'aborted', nrej, 'patterns', pat)
