"""Tesseract forced gaps for selected rows of a decoded chunk (dec72.py output).

    python gap72.py <pir> <q> <dec.npz> <out.npz> [select] [limit] [maxsec]
select: 'all' (default) or a .npy file of row positions.  FULL=1 in the environment also computes the class with
both observables flipped (calibration sets).  Writes rows, Wc (rows, 4) class weights (nats, inf = low confidence), low, cpu (s per class),
chat (GARI class index c0 + 2 c1), gap (nats); partial results are saved every 50 rows, so a run can be resumed.
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mirror72 import JointMirror  # noqa: E402
from tess72 import TessGap, forced_gap  # noqa: E402

FULL = os.environ.get("FULL", "0") == "1"


def main():
    pir, q, decf, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
    select = sys.argv[5] if len(sys.argv) > 5 else 'all'
    limit = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    maxsec = float(sys.argv[7]) if len(sys.argv) > 7 else 1e30
    z = np.load(decf)
    nd = int(z['nd'])
    S = len(z['F'])
    if select == 'all':
        rows = np.arange(S)
    else:
        rows = np.load(select)
    if limit:
        rows = rows[:limit]
    chat = (z['pred'][:, 0].astype(int) + 2 * z['pred'][:, 1].astype(int))
    done = {}
    if os.path.exists(out):
        o = np.load(out)
        for i, r in enumerate(o['rows']):
            done[int(r)] = (o['Wc'][i], o['low'][i], o['cpu'][i])
    M = JointMirror(pir, q)
    T = TessGap(M.dem())
    syn_all = np.unpackbits(z['syn'], axis=1)[:, :nd]
    t0 = time.time()
    n_new = 0

    def save():
        rr = np.array(sorted(done), dtype=np.int64)
        Wc = np.array([done[r][0] for r in rr]).reshape(-1, 4)
        low = np.array([done[r][1] for r in rr]).reshape(-1, 4)
        cpu = np.array([done[r][2] for r in rr]).reshape(-1, 4)
        g = forced_gap(Wc, chat[rr], np.full(len(rr), np.inf)) if len(rr) else np.zeros(0)
        np.savez(out + '.tmp.npz', rows=rr, Wc=Wc, low=low, cpu=cpu, chat=chat[rr], gap=g,
                 settings=str(T.settings), q=q, full=FULL)
        os.replace(out + '.tmp.npz', out)

    for r in rows:
        r = int(r)
        if r in done:
            continue
        if time.time() - t0 > maxsec:
            break
        W, low, cpu = T.class_weights(syn_all[r], chat=int(chat[r]), full=FULL)
        done[r] = (W, low, cpu)
        n_new += 1
        if n_new % 50 == 0:
            save()
            print('gap72 %d new rows, %.0fs, %.3f s per row' % (n_new, time.time() - t0, (time.time() - t0) / n_new),
                  flush=True)
    save()
    print('gap72 done: %d rows (%d new) in %.0fs' % (len(done), n_new, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
