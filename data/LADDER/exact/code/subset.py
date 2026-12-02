"""LADDER exact: write the fault lists of a subset of single faults (by kind) and remap multi-mode output j.
    python3 subset.py make <singles.lists> <sig.json> <out.lists> <out.map.json>     (subset: faults that touch Q)
    python3 subset.py remap <map.json> <in.jsonl> <out.jsonl>"""
import json, sys
if sys.argv[1] == 'make':
    chunks = open(sys.argv[2]).read().split('%\n')
    sig = json.load(open(sys.argv[3]))
    sel = [e['j'] for e in sig if e['kind'] != 'free']
    open(sys.argv[4], 'w').write('%\n'.join(chunks[j] for j in sel))
    json.dump(sel, open(sys.argv[5], 'w'))
    print(len(sel), 'faults')
else:
    m = json.load(open(sys.argv[2]))
    with open(sys.argv[4], 'w') as fo:
        for line in open(sys.argv[3]):
            d = json.loads(line)
            d['j'] = m[d['j']]
            fo.write(json.dumps(d, separators=(',', ':')) + '\n')
