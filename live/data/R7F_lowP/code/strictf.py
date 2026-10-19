# campaign production-pass failures at est <= theta: chunk, shots, ok-row index, est, 1-F
import glob, json, sys, numpy as np
theta = float(sys.argv[1]); out = []
for d in sys.argv[2:]:
    for st in sorted(f[:-12] for f in glob.glob(d + '/*.engine.json')):
        qs = glob.glob(st + '.jsonl.q*.npz')
        if not qs: continue
        z = np.load(qs[0]); e = 0.75 * z['pwX'] + z['pwZ']; b = 1 - z['F']
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        for i in np.flatnonzero((b > 1e-6) & (e <= theta)):
            out.append([st, n, int(i), float(e[i]), float(b[i]), len(e)])
print(json.dumps(out))
