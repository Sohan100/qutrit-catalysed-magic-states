"""Decoder plug-in layer for the BB baseline.

A decoder is one function

    decode(H, priors, syndromes, **opts) -> (predictions, soft)

  H          scipy.sparse.csc_matrix (n_det x n_err), uint8, the detector-error-model check matrix
  priors     float array (n_err,), the DEM error probabilities
  syndromes  uint8 array (shots, n_det)
  predictions uint8 array (shots, n_err), the decoder's error estimate (the harness applies the observable
             matrix L to it), or, if the decoder predicts observables directly, a dict {'obs': (shots, k)}
  soft       None or a dict of per-shot arrays (for example 'converged', 'weight', 'iters')

Register a new decoder with @register('name').  The harness calls it with the same H and priors for every batch
of one run, so decoders may cache their setup (see _cache below).  Shots with an all-zero syndrome are never passed
in: the harness predicts no error for them.
"""
import time
import numpy as np

DECODERS = {}
_cache = {}


def register(name):
    def deco(fn):
        DECODERS[name] = fn
        return fn
    return deco


def _key(H, priors, opts):
    return (id(H), H.shape, H.nnz, float(np.sum(priors)), tuple(sorted(opts.items())))


def _get(builder, H, priors, opts):
    k = _key(H, priors, opts)
    if k not in _cache:
        if len(_cache) > 8:
            _cache.clear()
        _cache[k] = builder()
    return _cache[k]


def _run_ldpc(dec, syndromes, H):
    shots = syndromes.shape[0]
    out = np.zeros((shots, H.shape[1]), dtype=np.uint8)
    conv = np.zeros(shots, dtype=bool)
    iters = np.zeros(shots, dtype=np.int32)
    for s in range(shots):
        out[s] = dec.decode(syndromes[s])
        conv[s] = dec.converge
        iters[s] = dec.iter
    return out, dict(converged=conv, iters=iters)


@register('bposd')
def bposd(H, priors, syndromes, max_iter=1000, bp_method='minimum_sum', ms_scaling_factor=0.0,
          osd_method='osd_cs', osd_order=7, schedule='parallel'):
    from ldpc import BpOsdDecoder
    opts = dict(max_iter=max_iter, bp_method=bp_method, ms_scaling_factor=ms_scaling_factor,
                osd_method=osd_method, osd_order=osd_order, schedule=schedule)
    dec = _get(lambda: BpOsdDecoder(H, error_channel=list(priors), **opts), H, priors, opts)
    out, soft = _run_ldpc(dec, syndromes, H)
    soft['weight'] = out.astype(np.float64) @ np.log((1 - priors) / priors)
    return out, soft


@register('bplsd')
def bplsd(H, priors, syndromes, max_iter=1000, bp_method='minimum_sum', ms_scaling_factor=0.0,
          lsd_method='lsd_cs', lsd_order=7, schedule='parallel'):
    from ldpc import BpLsdDecoder
    opts = dict(max_iter=max_iter, bp_method=bp_method, ms_scaling_factor=ms_scaling_factor,
                lsd_method=lsd_method, lsd_order=lsd_order, schedule=schedule)
    dec = _get(lambda: BpLsdDecoder(H, error_channel=list(priors), **opts), H, priors, opts)
    out, soft = _run_ldpc(dec, syndromes, H)
    soft['weight'] = out.astype(np.float64) @ np.log((1 - priors) / priors)
    return out, soft


def parse_spec(spec):
    """'bposd:osd_order=10,max_iter=100,bp_method=product_sum' -> ('bposd', {...})."""
    if ':' not in spec:
        return spec, {}
    name, rest = spec.split(':', 1)
    opts = {}
    for kv in rest.split(','):
        if not kv:
            continue
        k, v = kv.split('=')
        try:
            v = int(v)
        except ValueError:
            try:
                v = float(v)
            except ValueError:
                pass
        opts[k] = v
    return name, opts


def run(spec, H, priors, syndromes):
    """Decode with a spec string; returns (predictions, soft, seconds)."""
    name, opts = parse_spec(spec)
    t0 = time.time()
    pred, soft = DECODERS[name](H, priors, syndromes, **opts)
    return pred, soft, time.time() - t0
