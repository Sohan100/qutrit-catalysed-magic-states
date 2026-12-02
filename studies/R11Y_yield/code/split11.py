"""R11Y: split an abort=0 engine chunk into the abort=1-equivalent base record (unflagged rows, identical to an abort=1
run with the same seed: the engine draws per shot) and the flagged rows (some copy flag CPF fired).
    python3 split11.py <tag>      reads <tag>.all.jsonl and <tag>.all.engine.json,
    writes <tag>.jsonl (unflagged rows), <tag>.engine.json (aborted = flagged rows, abort tick 156), <tag>.flag.jsonl"""
import sys, json
tag = sys.argv[1]
pir_cpf = set(int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else '368,369,370,371,372,373'.split(',')))
eng = json.load(open(tag + '.all.engine.json'))
nb = nf = 0
with open(tag + '.all.jsonl') as fi, open(tag + '.jsonl', 'w') as fb, open(tag + '.flag.jsonl', 'w') as ff:
    for l in fi:
        d = json.loads(l)
        if pir_cpf & set(d.get('det', [])):
            ff.write(l); nf += 1
        else:
            fb.write(l); nb += 1
a = eng['agg']
assert a['counts']['aborted'] == 0 and nb + nf == a['shots'], (a['counts'], nb, nf)
a['counts']['aborted'] = nf
a['counts']['completed'] = nb - a['counts']['accepted']
a['abort_hist'] = {'156': nf}
a['r11y_split'] = dict(base=nb, flagged=nf)
json.dump(eng, open(tag + '.engine.json', 'w'))
print('base', nb, 'flagged', nf)
