"""R11Y: split a shot jsonl(.gz) into unflagged and flagged rows (CPF ids from the PIR tags).
    python3 splitj.py <pir> <in jsonl[.gz]> <out base jsonl> <out flag jsonl>"""
import sys, json, gzip
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
pir, src, ob, of = sys.argv[1:5]
tags = pir_det_tags(pir); cpf = set(j for j in tags if 'CPF' in tags[j])
op = gzip.open(src, 'rt') if src.endswith('.gz') else open(src)
nb = nf = 0
with open(ob, 'w') as fb, open(of, 'w') as ff:
    for l in op:
        d = json.loads(l)
        if cpf & set(d.get('det', [])):
            ff.write(l); nf += 1
        else:
            fb.write(l); nb += 1
print('base', nb, 'flagged', nf)
