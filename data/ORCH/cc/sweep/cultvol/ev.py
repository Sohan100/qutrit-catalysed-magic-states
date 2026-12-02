"""EV per attempt for every finished volume run in this folder: sum(hist * vol_qt_total) / n_total / vol_tpr, as
R8C_confirm (NOTES M1) computed it from R7V's chunks. Writes ev.json."""
import glob, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for f in sorted(glob.glob(HERE + '/*.npz')):
    if '.partial' in f or '.tmp' in f:
        continue
    z = np.load(f)
    n = int(z['n_total'])
    ev = float((z['hist'].sum(0) * z['vol_qt_total']).sum()) / n / float(z['vol_tpr'])
    rows.append(dict(noise=str(z['noise']), d1=int(z['d1']), p=float(z['p']), n_total=n, n_acc=int(len(z['F'])),
                     EV=ev, seed=int(z['seed']), file=os.path.basename(f)))
    print('%-7s d%d p=%-7g n=%7d acc=%7d EV=%.0f' % (rows[-1]['noise'], rows[-1]['d1'], rows[-1]['p'], n, rows[-1]['n_acc'], ev))
json.dump(rows, open(HERE + '/ev.json', 'w'), indent=1)
