"""Convert a protosim single-mode dump (rows {"loc":..,"k":..,"sample":..,"op":..,"tick":..,["blk":..,]"p":[..],"shot":{..})
into the per-shot jsonl that t60t and the stack read (shot fields at top level, s = row index, loc/k/sample/op/tick
appended), and write <tag>.engine.json with agg.shots = number of rows.
    python conv_single.py <raw.jsonl> <tag>"""
import json, sys
raw, tag = sys.argv[1], sys.argv[2]
n = 0
hist = {}
with open(raw) as f, open(tag + '.jsonl', 'w') as g:
    for line in f:
        line = line.strip()
        if not line.startswith('{"loc"'):
            continue
        i = line.index('"shot":')
        head = json.loads(line[:i].rstrip(',') + '}')
        body = line[i + 7:]
        # older builds leave the outer brace open, newer ones close it
        try:
            shot = json.loads(body)
        except json.JSONDecodeError:
            shot = json.loads(body[:-1])
        if isinstance(shot, dict) and 'shot' in shot:
            shot = shot['shot']
        shot['s'] = n
        for k in ('loc', 'k', 'sample', 'op', 'tick'):
            shot[k] = head[k]
        hist[shot['st']] = hist.get(shot['st'], 0) + 1
        g.write(json.dumps(shot, separators=(',', ':')) + '\n')
        n += 1
json.dump({'agg': {'shots': n, 'abort_hist': {}, 'single_status': hist}}, open(tag + '.engine.json', 'w'))
print('rows', n, hist)
