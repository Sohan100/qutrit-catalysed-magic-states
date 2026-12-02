"""Lambda prior q of the decoder: the current design's rule (studies/ORCH/cc/sweep/swplan.py, no-RC families of Oct 22),
q0 = q_tuned * p / p_tuned with q_tuned = 9e-5 (SD6, sd6P) and 1.4e-5 (SI1000, siP) at p_tuned = 1e-3."""
TUNED = {'SD6': (9e-5, 1e-3), 'SI1000': (1.4e-5, 1e-3)}


def q0(noise, p):
    qt, pt = TUNED[noise]
    return qt * float(p) / pt
