# Reduce natural chunks to per-cut statistics (laptop side).  Agent R7H_transients.
#   python natred.py <out.json> <glob of npz> [...]      (engine json: <stem>.engine.json beside <stem>.<v>.npz)
import sys, json, glob, os
import numpy as np
outp = sys.argv[1]
files = sorted(set(f for g in sys.argv[2:] for f in glob.glob(g)))
CUTS = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 3e-9, 1e-9, 3e-10, 1e-10, 3e-11]
n_tot = 0; E = []; Fs = []
for f in files:
    stem = f.rsplit('.', 2)[0]
    n_tot += json.load(open(stem + '.engine.json'))['agg']['shots']
    z = np.load(f); E.append(z['est']); Fs.append(z['F'])
est = np.concatenate(E) if E else np.zeros(0); F = np.concatenate(Fs) if Fs else np.zeros(0)
bad = 1 - F > 1e-6
rows = []
for c in CUTS:
    m = est <= c
    rows.append(dict(cut=c, n=int(m.sum()), k=int((m & bad).sum()), sum_est=float(est[m].sum()), sum_infid=float((1 - F[m]).sum()),
                     fail_est=sorted([float(x) for x in est[m & bad]])[:20]))
json.dump(dict(files=[os.path.basename(f) for f in files], n_total=n_tot, n_acc=int(len(est)), rows=rows), open(outp, 'w'))
print('%d files, %d attempts, %d accepted, failures %d' % (len(files), n_tot, len(est), int(bad.sum())))
