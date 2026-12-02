"""R12R: in-process patches that make the production pipeline (t60t / t60s, C stage, growth stage) RC-aware.
Import before the pipeline code.  PIRs without RC decoders (RTDEC id >= 950) behave exactly as before.
  CatalystSeries.accept_matrix2: rows with RC activity are accepted on the X side when code/rcmodel.py explains
      their X-check deviations (Z side TL2 as before); rows without RC activity keep TL2.
  TransientExtras.extras: RC rows get the RC dephasing extras instead of the 2-fault transient extras.
  CatPosterior.explain2: never recovers an RC row (C's model has no RC)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/data/C_catrule/code', HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np
import post.softcat as _sc
import post.liftgap_t as _lt
import catpost as _cp
from rcmodel import RCModel

_MODELS = {}


def model(pir):
    m = _MODELS.get(pir)
    if m is None:
        m = _MODELS[pir] = RCModel(pir)
    return m


_cs_init = _sc.CatalystSeries.__init__
_cs_acc2 = _sc.CatalystSeries.accept_matrix2


def cs_init(self, pir_path):
    _cs_init(self, pir_path)
    self._r12_pir = pir_path


def cs_acc2(self, D):
    ok = _cs_acc2(self, D)
    rc = model(self._r12_pir)
    if not rc.active:
        return ok
    D = np.asarray(D, dtype=np.uint8)
    act = rc.activity(D)
    if act.any():
        idx = np.flatnonzero(act)
        zok = rc.ztl2(D[idx])
        prep_ok = ~D[np.ix_(idx, self.prep)].any(axis=1) if self.prep else np.ones(len(idx), bool)
        xok = rc.accept_x(D[idx])
        ok = ok.copy()
        ok[idx] = zok & prep_ok & xok
    return ok


_te_init = _lt.TransientExtras.__init__
_te_extras = _lt.TransientExtras.extras


def te_init(self, pir_path, lg, mirror, lam_soft, kappa=0.2, scale=1.0):
    _te_init(self, pir_path, lg, mirror, lam_soft, kappa=kappa, scale=scale)
    self._r12_pir = pir_path


def te_extras(self, D_row, pat=None):
    rc = model(self._r12_pir)
    if rc.active and rc.activity(D_row):
        return rc.extras(np.asarray(D_row), self._outcome_sigs, te=lambda pt: _te_extras(self, D_row, pt) if pt else [])
    return _te_extras(self, D_row, pat)


_cp_init = _cp.CatPosterior.__init__
_cp_explain2 = _cp.CatPosterior.explain2


def cp_init(self, pir_path, *a, **k):
    _cp_init(self, pir_path, *a, **k)
    self._r12_pir = pir_path


def cp_explain2(self, D_row, fin, syn0, lam_raw):
    rc = model(self._r12_pir)
    if rc.active and rc.activity(D_row):
        return None
    return _cp_explain2(self, D_row, fin, syn0, lam_raw)


_sc.CatalystSeries.__init__ = cs_init
_sc.CatalystSeries.accept_matrix2 = cs_acc2
_lt.TransientExtras.__init__ = te_init
_lt.TransientExtras.extras = te_extras
_cp.CatPosterior.__init__ = cp_init
_cp.CatPosterior.explain2 = cp_explain2
