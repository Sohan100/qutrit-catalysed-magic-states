"""Cheap first stage of the soft score: a forced gap from a Tesseract search with a very small beam.

The forced gap of tess72.py costs about 4 to 15 s per shot on this DEM.  The first stage runs the same forced decodes
(GARI's class and the two single flips) with beam B1 and one detector order (about 0.1 to 0.3 s per shot) and
flags a shot for the full Tesseract gap when

    any of its three cheap decodes reports low confidence, or GARI has no converged member in either run, or
    gap_cheap < threshold (dB).

A narrow beam can only miss light solutions, so it can overestimate the weight of either class; the threshold is
therefore calibrated on shots whose full gap is known (calib72.py) and checked on fresh shots.

    python stage1.py <pir> <q> <dec.npz> <threshold dB> [beam] [rows.npy]
writes <dec.npz minus .dec.npz>.stage1.npz with rows, W1 (rows, 4) cheap class weights (nan = not computed),
low1, g1 (cheap gap, dB), flag (over all rows of the chunk), threshold, beam, cpu.
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mirror72 import JointMirror  # noqa: E402
from tess72 import TessGap, forced_gap, DB  # noqa: E402

BEAM1 = 2


def cheap_gaps(T, syn, chat):
    S = len(chat)
    W = np.full((S, 4), np.nan)
    low = np.zeros((S, 4), dtype=bool)
    cpu = np.zeros(S)
    for i in range(S):
        w, l, c = T.class_weights(syn[i], chat=int(chat[i]), full=False)
        W[i], low[i], cpu[i] = w, l, c.sum()
    g = forced_gap(W, chat, np.full(S, np.inf)) * DB
    return W, low, g, cpu


def main():
    pir, q, decf, thr = sys.argv[1], float(sys.argv[2]), sys.argv[3], float(sys.argv[4])
    beam = int(sys.argv[5]) if len(sys.argv) > 5 else BEAM1
    z = np.load(decf)
    nd = int(z['nd'])
    S = len(z['F'])
    rows = np.load(sys.argv[6]) if len(sys.argv) > 6 else np.arange(S)
    M = JointMirror(pir, q)
    T = TessGap(M.dem(), beam=beam, nord=1, pq=20000)
    syn = np.unpackbits(z['syn'], axis=1)[:, :nd][rows]
    chat = (z['pred'][:, 0].astype(int) + 2 * z['pred'][:, 1].astype(int))[rows]
    t0 = time.time()
    nonconv = (z['nconv'][rows] == 0).any(axis=1)
    if np.isinf(thr):
        # no first stage: every shot goes to the full Tesseract gap
        W = np.full((len(rows), 4), np.nan)
        low = np.zeros((len(rows), 4), dtype=bool)
        g = np.full(len(rows), np.nan)
        cpu = np.zeros(len(rows))
        fl = np.ones(len(rows), dtype=bool)
    else:
        W, low, g, cpu = cheap_gaps(T, syn, chat)
        # a low-confidence class counts as +inf in the cheap gap (no light solution found); GARI's own class
        # low-confidence makes the gap nan and flags the shot
        fl = nonconv | ~(g >= thr)
    flag = np.zeros(S, dtype=bool)
    flag[rows] = fl
    out = decf[:-8] + '.stage1.npz' if len(sys.argv) <= 6 else decf[:-8] + '.stage1_rows.npz'
    np.savez(out, rows=rows, W1=W, low1=low, g1=g, flag=flag, threshold=thr, beam=beam, cpu=cpu,
             settings=str(T.settings))
    print('stage1 %s: %d rows, flagged %d (%.2f%%), %.3f s per row, %.0fs' % (
        os.path.basename(decf), len(rows), int(fl.sum()), 100.0 * fl.mean(), cpu.mean(), time.time() - t0))


if __name__ == '__main__':
    main()
