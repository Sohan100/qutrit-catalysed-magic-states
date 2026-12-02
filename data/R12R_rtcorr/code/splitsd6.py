"""R12R2: split a shot jsonl(.gz) into unflagged and flagged rows (flags: CPF, or FLAG with PS, as split12.py).
    python3 splitsd6.py <pir> <in jsonl[.gz]> <out base jsonl> <out flag jsonl>"""
import sys, json, gzip
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
pir, src, ob, of = sys.argv[1:5]
tags = pir_det_tags(pir)
cpf = set(j for j, t in tags.items() if ('CPF' in t or 'FLAG' in t) and 'PS' in t)
op = gzip.open(src, 'rt') if src.endswith('.gz') else open(src)
nb = nf = 0
with open(ob, 'w') as fb, open(of, 'w') as ff:
    for l in op:
        if '"det"' in l and cpf & set(json.loads(l).get('det', [])):
            ff.write(l); nf += 1
        else:
            fb.write(l); nb += 1
print('base', nb, 'flagged', nf, 'flag dets', len(cpf))
