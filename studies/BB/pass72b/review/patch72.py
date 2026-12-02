"""Reviewer: a builder patch for screening only. build72.py's zevery rounds do not wait for the colz ancillas that a
colz round measured just before (outer72.emit_round then asserts). The patch starts such a round one tick after the
last outer-ancilla measurement placed so far. It changes nothing when no zevery round is asked for."""
import sys

sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72b/code')
import mkpir  # noqa: E402,F401  (puts protosim on the path)
import build72  # noqa: E402

_orig = build72._Builder.between_layers


def _between_layers(self, g, r, t_after, jit):
    L = self.oec.get('zevery')
    if L and (r + 1) % L == 0 and build72.O._LAST_MEAS:
        t_after = max(t_after, max(build72.O._LAST_MEAS.values()) + 1)
    return _orig(self, g, r, t_after, jit)


build72._Builder.between_layers = _between_layers
