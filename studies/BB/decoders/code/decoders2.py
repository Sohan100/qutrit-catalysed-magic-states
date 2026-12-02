"""Decoders for the benchmark, all behind one interface.

    dec = make(name, dem)          dem is points.DEM (memory-basis sector) of the point
    out = dec.decode(syn, dets)    syn: (n_det,) uint8 memory-basis syndrome; dets: (n_det_full,) full record
      returns dict with 'err' (n_err,) uint8 error estimate on the memory-basis DEM, or 'obs' (k,) uint8, plus
      per-shot soft fields: 'conv' (bool), 'iters' (int), and decoder-specific extras.

Settings follow the literature-review decision (LITERATURE.md):
  relay      Relay-BP-5, relay_bp 0.2.2 RelayDecoderF32, gamma0 0.125, pre_iter 80, 300 sets of 60 iterations,
             stop after 5 converged solutions; memory interval [-0.24, 0.66] (gross, 2506.01779) or
             [-0.19, 0.26] ([[72,12,6]] idling, 2605.20346).
  relay_alt  the same with the other interval (paired tuning check).
  relay1     Relay-BP-1 (stop after the first converged solution), the cheap variant.
  bposd      ldpc BpOsdDecoder, minimum_sum, ms_scaling_factor 1.0, 200 iterations, OSD-CS order 10.
  bplsd      ldpc BpLsdDecoder, minimum_sum, ms_scaling_factor 1.0, 30 iterations, LSD order 0.
  gari       GARI-NMS (astra-decoders/gari-nms C core) on the full XYZ DEM, see gari_adapter.py.
  tess       Tesseract short-beam preset (beam 15, beam climbing, no-revisit, pqlimit 2e5, 16 detector orders).
"""
import sys
sys.dont_write_bytecode = True
import numpy as np

INTERVAL = {72: (-0.19, 0.26), 90: (-0.24, 0.66), 144: (-0.24, 0.66)}
ALT_INTERVAL = {72: (-0.24, 0.66), 90: (-0.19, 0.26), 144: (-0.161, 0.815)}
TESS_SO = '@QCAT_ROOT@/studies/BB/decoders/src/tesseract-decoder/src'


class RelayDec:
    def __init__(self, dem, n, stop_nconv=5, interval=None, gamma0=0.125, pre_iter=80, num_sets=300,
                 set_max_iter=60, seed=0):
        import relay_bp
        import scipy.sparse as sp
        interval = interval or INTERVAL[n]
        self.settings = dict(gamma0=gamma0, pre_iter=pre_iter, num_sets=num_sets, set_max_iter=set_max_iter,
                             gamma_dist_interval=tuple(interval), stop_nconv=stop_nconv, seed=seed)
        H = sp.csr_matrix(dem.H, dtype=np.uint8)
        self.dec = relay_bp.RelayDecoderF32(H, error_priors=dem.priors.astype(np.float64), **self.settings)

    def decode(self, syn, dets=None):
        r = self.dec.decode_detailed(syn.astype(np.uint8))
        return dict(err=np.asarray(r.decoding, dtype=np.uint8), conv=bool(r.success), iters=int(r.iterations))


class LdpcDec:
    def __init__(self, dem, kind, **opts):
        from ldpc import BpOsdDecoder, BpLsdDecoder
        self.kind = kind
        if kind == 'bposd':
            o = dict(max_iter=200, bp_method='minimum_sum', ms_scaling_factor=1.0, osd_method='osd_cs',
                     osd_order=10, schedule='parallel')
            o.update(opts)
            self.dec = BpOsdDecoder(dem.H, error_channel=list(dem.priors), **o)
        else:
            o = dict(max_iter=30, bp_method='minimum_sum', ms_scaling_factor=1.0, lsd_method='lsd_0',
                     lsd_order=0, schedule='parallel')
            o.update(opts)
            self.dec = BpLsdDecoder(dem.H, error_channel=list(dem.priors), **o)
        self.settings = o

    def decode(self, syn, dets=None):
        e = self.dec.decode(syn)
        return dict(err=np.asarray(e, dtype=np.uint8), conv=bool(self.dec.converge), iters=int(self.dec.iter))


class TessDec:
    """Tesseract on the memory-basis DEM (split decoding, same matrices as the BP decoders)."""

    def __init__(self, dem, stem, preset='short', sdem=None):
        for pth in (TESS_SO + '/py', TESS_SO):
            if pth not in sys.path:
                sys.path.insert(0, pth)
        import stim
        from tesseract_decoder import tesseract, utils
        self.sdem = sdem if sdem is not None else stim.DetectorErrorModel.from_file(
            '@QCAT_ROOT@/studies/BB/decoders/dem/%s.Z.dem' % stem)
        beam, pq, nord = (15, 200000, 16) if preset == 'short' else (20, 1000000, 21)
        self.settings = dict(det_beam=beam, beam_climbing=True, no_revisit_dets=True, merge_errors=True,
                             pqlimit=pq, num_det_orders=nord, seed=2384753)
        cfg = tesseract.TesseractConfig(dem=self.sdem, det_beam=beam, beam_climbing=True, no_revisit_dets=True,
                                        merge_errors=True, pqlimit=pq, num_det_orders=nord,
                                        det_order_method=utils.DetOrder.DetIndex, seed=2384753)
        self.dec = cfg.compile_decoder()
        self.k = self.sdem.num_observables
        self.n_err = self.sdem.num_errors
        # error indices returned by Tesseract refer to the flattened DEM; they match our H columns when the DEM
        # has one error instruction per column (checked here)
        self.map_ok = (self.n_err == dem.H.shape[1])

    def decode(self, syn, dets=None):
        errs = list(self.dec.decode_to_errors(np.ascontiguousarray(syn, dtype=bool)))
        low = bool(self.dec.low_confidence_flag)
        obs = np.asarray(self.dec.get_observables_from_errors(errs), dtype=np.uint8)
        cost = float(self.dec.cost_from_errors(errs))
        return dict(obs=obs, conv=not low, iters=len(errs), cost=cost)

    def decode_err(self, syn):
        """(error vector on our H columns or None, observables, cost, low-confidence flag)."""
        errs = list(self.dec.decode_to_errors(np.ascontiguousarray(syn, dtype=bool)))
        low = bool(self.dec.low_confidence_flag)
        obs = np.asarray(self.dec.get_observables_from_errors(errs), dtype=np.uint8)
        cost = float(self.dec.cost_from_errors(errs))
        e = None
        if self.map_ok:
            e = np.zeros(self.n_err, dtype=np.uint8)
            for j in errs:
                e[j] ^= 1
        return e, obs, cost, low


class BeamDec:
    """IonQ beam search (ionq-publications/BeamSearchDecoder, CC BY-NC-SA 4.0), presets of 2512.07057:
    beam64 = beam64_640iters (max_rounds 20, beam 64, 40 initial iterations, 30 per round), beam8 = beam8_230iters."""

    def __init__(self, dem, preset):
        bdir = '@QCAT_ROOT@/studies/BB/decoders/src/BeamSearchDecoder'
        if bdir not in sys.path:
            sys.path.insert(0, bdir)
        from decoder.beam_search_decoder import BeamSearchDecoder
        if preset == 'beam64':
            o = dict(max_rounds=20, beam_width=64, num_results=1, initial_iters=40, iters_per_round=30)
        else:
            o = dict(max_rounds=10, beam_width=8, num_results=1, initial_iters=30, iters_per_round=20)
        self.settings = o
        self.dec = BeamSearchDecoder(pcm=dem.H.tocsr(), error_channel=list(dem.priors), **o)

    def decode(self, syn, dets=None):
        e = np.asarray(self.dec.decode(syn), dtype=np.uint8)
        return dict(err=e, conv=bool(self.dec.converge), iters=int(self.dec.iter))


class FullDEM:
    """The full (XYZ) DEM of a point: both detector types, every mechanism, as matrices."""

    def __init__(self, stem):
        import stim
        from gari_adapter import dem_matrices
        self.sdem = stim.DetectorErrorModel.from_file(
            '@QCAT_ROOT@/studies/BB/decoders/dem/%s.full.dem' % stem)
        H, pri, L = dem_matrices(self.sdem)
        self.H, self.priors, self.L = H.tocsc(), pri, L.toarray().astype(np.uint8)
        self.llr = np.log((1 - pri) / pri)


class TessFullDec:
    """Tesseract short beam on the full DEM (joint X/Z decoding, uses the other basis' detectors too)."""
    full = True

    def __init__(self, dem, stem, preset='short'):
        import stim
        sdem = stim.DetectorErrorModel.from_file(
            '@QCAT_ROOT@/studies/BB/decoders/dem/%s.full.dem' % stem)
        self.t = TessDec(dem, stem, preset, sdem=sdem)
        self.settings = dict(self.t.settings, dem='full')

    def decode(self, syn, dets):
        return self.t.decode(dets)


class RelayXYZ:
    """Relay-BP-5 on the full DEM (XYZ decoding), observables from the full DEM's L."""
    full = True

    def __init__(self, dem, stem, n, stop_nconv=5):
        import relay_bp
        import scipy.sparse as sp
        self.F = FullDEM(stem)
        self.settings = dict(gamma0=0.125, pre_iter=80, num_sets=300, set_max_iter=60,
                             gamma_dist_interval=tuple(INTERVAL[n]), stop_nconv=stop_nconv, seed=0)
        self.dec = relay_bp.RelayDecoderF32(sp.csr_matrix(self.F.H, dtype=np.uint8),
                                            error_priors=self.F.priors.astype(np.float64), **self.settings)
        self.settings['dem'] = 'full'

    def decode(self, syn, dets):
        r = self.dec.decode_detailed(dets.astype(np.uint8))
        e = np.asarray(r.decoding, dtype=np.uint8)
        obs = (self.F.L.astype(np.int64) @ e.astype(np.int64)) % 2
        return dict(obs=obs.astype(np.uint8), conv=bool(r.success), iters=int(r.iterations),
                    cost=float(e.astype(np.float64) @ self.F.llr))


def make(name, dem, stem):
    from points import parse_stem
    n = parse_stem(stem)['n']
    if name == 'relay':
        return RelayDec(dem, n, stop_nconv=5)
    if name == 'relay1':
        return RelayDec(dem, n, stop_nconv=1)
    if name == 'relay_alt':
        return RelayDec(dem, n, stop_nconv=5, interval=ALT_INTERVAL[n])
    if name == 'bposd':
        return LdpcDec(dem, 'bposd')
    if name == 'bplsd':
        return LdpcDec(dem, 'bplsd')
    if name == 'tess':
        return TessDec(dem, stem, 'short')
    if name == 'tess_long':
        return TessDec(dem, stem, 'long')
    if name == 'tess_full':
        return TessFullDec(dem, stem, 'short')
    if name == 'relay_xyz':
        return RelayXYZ(dem, stem, n)
    if name in ('beam64', 'beam8'):
        return BeamDec(dem, name)
    if name.startswith('gari'):
        import gari_adapter
        return gari_adapter.GariDec(stem, name)
    raise KeyError(name)
