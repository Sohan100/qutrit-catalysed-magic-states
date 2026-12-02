"""R11Y: split an abort=0 engine chunk into the base record (no copy flag fired, as an abort=1 run when the flags are the
only post-selected detectors) and the flagged rows.  Flags: detectors tagged CPF or FLAG and PS in <pir>.
    python3 split12.py <tag> <pir> [abort tick for flagged rows, default 1000000 = full pass volume]
reads <tag>.all.jsonl, <tag>.all.engine.json; writes <tag>.jsonl, <tag>.engine.json, <tag>.flag.jsonl"""
import sys, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
tag, pir = sys.argv[1], sys.argv[2]
at = sys.argv[3] if len(sys.argv) > 3 else '1000000'
tags = pir_det_tags(pir)
flag = set(j for j, t in tags.items() if ('CPF' in t or 'FLAG' in t) and 'PS' in t)
ps_other = set(j for j, t in tags.items() if 'PS' in t) - flag
assert not ps_other, ('other PS detectors', sorted(ps_other)[:5])
eng = json.load(open(tag + '.all.engine.json'))
nb = nf = 0
with open(tag + '.all.jsonl') as fi, open(tag + '.jsonl', 'w') as fb, open(tag + '.flag.jsonl', 'w') as ff:
    for l in fi:
        d = json.loads(l)
        if flag & set(d.get('det', [])):
            ff.write(l); nf += 1
        else:
            fb.write(l); nb += 1
a = eng['agg']
assert a['counts']['aborted'] == 0 and nb + nf == a['shots'], (a['counts'], nb, nf)
a['counts']['aborted'] = nf
a['counts']['completed'] = nb - a['counts']['accepted']
a['abort_hist'] = {at: nf}
a['r11y_split'] = dict(base=nb, flagged=nf, flag_dets=len(flag))
json.dump(eng, open(tag + '.engine.json', 'w'))
print('base', nb, 'flagged', nf)
