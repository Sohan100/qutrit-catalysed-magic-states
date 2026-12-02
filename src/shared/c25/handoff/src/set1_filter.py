"""Reader of the set-1 engine output (agent G12).  Writes the strict-accepted rows to a gzip file and, for every
completed row (finished but not accepted), tallies the compiled tick of its earliest fired detector, the attempt's
first rejecting event under the strict rule (the volume convention stops counting there).
    python3 set1_filter.py <engine rows: FIFO or jsonl> <pass pir> <acc.jsonl.gz> <first_tick.json>"""
import collections, gzip, json, sys

src, pir, acc, out = sys.argv[1:5]
det_tick = json.load(open(pir[:-4] + '.meta.json'))['det_tick']
hist = collections.Counter()
n_acc = n_comp = n_other = 0
with open(src, 'rb') as fin, gzip.open(acc, 'wb', compresslevel=1) as fo:
    for line in fin:
        if b'"st":"accepted"' in line:
            fo.write(line); n_acc += 1
        elif b'"st":"completed"' in line:
            dl = json.loads(line).get('det') or []
            hist[min(det_tick[d] for d in dl) if dl else -1] += 1
            n_comp += 1
        elif line.strip():
            n_other += 1
json.dump(dict(n_accepted=n_acc, n_completed=n_comp, n_other=n_other,
               first_tick={str(k): v for k, v in sorted(hist.items())}), open(out, 'w'))
