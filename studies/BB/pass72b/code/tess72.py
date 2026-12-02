"""Forced logical gap with Tesseract on the joint DEM of the pass (studies/BB/decoders/code/casecontrol.py, forced_dem,
extended to the two observables of the magic-state qubit).

We copy the DEM and add one detector per observable that every error flipping that observable also flips.  For a
shot with syndrome s and a class c = (c0, c1) of the two observables, Tesseract decodes (s, c0, c1); W*(c) is the
cost (sum of log-likelihood weights, nats) of its solution, +inf when it reports low confidence.  With GARI's class
c_hat the forced gap is

    gap = min_{c != c_hat} W*(c) - W*(c_hat)        (nats; dB = 10 / ln 10 times that)

as in studies/BB/decoders/REPORT.md, with Tesseract's own weight in GARI's class in place of min(W*(c_hat), W) (GARI
returns no weight on the real mechanisms of the DEM).  Two departures from the benchmark, both for cost (the
benchmark's short preset, beam 15 and 16 detector orders, takes 40 to 100 s per shot on this DEM, logs/tess_cfg.log):
beam 8, 2 detector orders by index, pqlimit 5e4 (equal weights on the test rows of logs/tess_cfg.log), and by default
only the classes c_hat, c_hat ^ (1, 0) and c_hat ^ (0, 1); the class with both observables flipped, about twice as
costly as the others, is computed on the calibration sets only (full=True), where we check that it is never the
minimum.

    T = TessGap(dem)
    Wc, low, cpu = T.class_weights(syn)        # (4,) weights of classes 00, 10, 01, 11 (index c0 + 2 c1)
"""
import os
import sys
import time

import numpy as np
import stim

TESS_SO = '@QCAT_ROOT@/studies/BB/decoders/src/tesseract-decoder/src'
for _p in (TESS_SO + '/py', TESS_SO):
    if _p not in sys.path:
        sys.path.insert(0, _p)

DB = 10.0 / np.log(10.0)


def forced_dem(dem):
    nd = dem.num_detectors
    k = dem.num_observables
    new = stim.DetectorErrorModel()
    for inst in dem.flattened():
        if inst.type == 'error':
            tg = inst.targets_copy()
            obs = [t.val for t in tg if t.is_logical_observable_id()]
            extra = [stim.target_relative_detector_id(nd + o) for o in range(k) if obs.count(o) % 2]
            new.append('error', inst.args_copy(), tg + extra)
        elif inst.type == 'detector':
            new.append(inst)
        else:
            new.append(inst)
    # make sure the extra detectors exist even if no error touched them
    for o in range(k):
        new.append('detector', [], [stim.target_relative_detector_id(nd + o)])
    return new


class TessGap:
    def __init__(self, dem, beam=8, pq=50000, nord=2, seed=2384753):
        from tesseract_decoder import tesseract, utils
        self.nd = dem.num_detectors
        self.k = dem.num_observables
        self.fdem = forced_dem(dem)
        self.settings = dict(det_beam=beam, beam_climbing=True, no_revisit_dets=True, merge_errors=True,
                             pqlimit=pq, num_det_orders=nord, det_order_method='DetIndex', seed=seed)
        cfg = tesseract.TesseractConfig(dem=self.fdem, det_beam=beam, beam_climbing=True, no_revisit_dets=True,
                                        merge_errors=True, pqlimit=pq, num_det_orders=nord,
                                        det_order_method=utils.DetOrder.DetIndex, seed=seed)
        self.dec = cfg.compile_decoder()
        # symptom of every (merged) error of the forced DEM, to verify solutions
        self._sym = None

    def class_weights(self, syn, chat=None, full=True):
        """W (4,): weights of classes c0 + 2 c1 (nan where not computed), low-confidence flags, cpu seconds."""
        syn = np.asarray(syn, dtype=bool)
        W = np.full(4, np.nan)
        low = np.zeros(4, dtype=bool)
        cpu = np.zeros(4)
        classes = range(4) if (full or chat is None) else (chat, chat ^ 1, chat ^ 2)
        for c in classes:
            W[c] = np.inf
            sa = np.concatenate([syn, [bool(c & 1), bool(c & 2)]])
            t0 = time.thread_time()
            errs = list(self.dec.decode_to_errors(np.ascontiguousarray(sa)))
            low[c] = bool(self.dec.low_confidence_flag)
            if not low[c]:
                W[c] = float(self.dec.cost_from_errors(errs))
            cpu[c] = time.thread_time() - t0
        return W, low, cpu


def forced_gap(Wc, chat, W):
    """Wc (S, 4) class weights, chat (S,) base-decoder class index, W (S,) base-decoder weight -> gap (S,) nats."""
    Wc = np.asarray(Wc, dtype=float)
    S = Wc.shape[0]
    chat = np.asarray(chat, dtype=int)
    own = Wc[np.arange(S), chat]
    other = Wc.copy()
    other[np.arange(S), chat] = np.nan
    with np.errstate(all='ignore'):
        mo = np.nanmin(np.where(np.isnan(other), np.inf, other), axis=1)
        return mo - np.minimum(own, np.asarray(W, dtype=float))
