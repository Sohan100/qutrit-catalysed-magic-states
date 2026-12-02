"""The sweep in p, fixed before any sweep data (CC_NOTES.md, Oct 19 08:45 and Oct 20 entries). Every sweep script reads
its grid, families, q grid and tuning rule from here.

Grid: 16 values of p. Families: the RC family (final designs at 5e-4) for p <= 3e-3, the no-RC family (final designs at
1e-3) for p >= 2e-4, so both run from 2e-4 to 3e-3.

q tuning on training seeds (140001 up, never held-out), as follows:
  1. q0(p) scales the family's tuned q linearly with p from the p it was tuned at.
  2. Each training chunk runs the engine once and is decoded at q0 x {1/4, 1/2, 1, 2, 4}.
  3. Score of a q: yield per attempt at P <= T(p), from the SF0c53 hist of the training chunks, cuts as score8c.py.
     T(p) = 1e-5 for 5e-4 <= p <= 1e-3, and 1e-5 (p / 5e-4)^2 below, 1e-5 (p / 1e-3)^2 above, so the target follows the
     two-fault scaling of P and is the comparison's own target where the final designs were tuned.
  4. The q with the highest score wins. The choice counts only when the winner's cut keeps at least 10 failures.
     Otherwise the training data cannot tell the q values apart and we keep q0.
  5. A winner at the edge of the grid gets one more q a factor 2 beyond it, decoded on the same training chunks.
  Validation first: at the final designs' own p the rule must pick a q within a factor 2 of the tuned value.

Validation result (Oct 21): q does not move the score within a factor 16 at the four final designs (CC_NOTES.md).
Sohan kept the tuning. Shortcut added before the other 44 points ran: each point is first decoded at q0 only. The
other four q are decoded only if the q0 cut keeps at least GATE_K = 5 failures, half the rule's minimum. Below that no
q can reach MIN_K on the same samples (the validation saw equal counts at every q), so the rule's answer is q0 anyway.
"""
import math

P_GRID_OCT20 = ['0.000001', '0.00001', '0.00003', '0.0001', '0.0002', '0.0003', '0.0005', '0.0007', '0.001', '0.0015',
                '0.002', '0.003', '0.005', '0.01', '0.03', '0.1']
# Oct 22: Sohan narrowed the grid to 1e-5 .. 1e-2 (like the earlier code-set figure), dropped the RC family (it barely
# helps), and stopped the q tuning (no point moved off q0). Every point now runs the no-RC design at q0 only, and its
# q0 chunks count as the sample at that p, since q0 is fixed by rule and never chosen from the data.
# Oct 22 later: Sohan extended the low end to 1e-7 (yield and volume sampled, infidelity there from extrapolation)
P_GRID = ['0.0000001', '0.0000003', '0.000001', '0.000003', '0.00001', '0.00003', '0.0001', '0.0002', '0.0003', '0.0005', '0.0007', '0.001', '0.0015', '0.002', '0.003',
          '0.005', '0.01']
# Oct 24: Sohan set the range for everything we simulate or compare to 1e-4 <= p <= 1e-2. The Oct 22 grid is kept as
# P_GRID_OCT22 (its points outside the range were run and stay on disk, but no figure or comparison uses them).
P_GRID_OCT22 = P_GRID
P_MIN, P_MAX = 1e-4, 1e-2
P_GRID = [p for p in P_GRID_OCT22 if P_MIN <= float(p) <= P_MAX]
TUNED = {'sd6RA': (2.1e-5, 5e-4), 'siR2': (7e-6, 5e-4), 'sd6P': (9e-5, 1e-3), 'siP': (1.4e-5, 1e-3)}
NOISE = {'sd6RA': 'SD6', 'sd6P': 'SD6', 'siR2': 'SI1000', 'siP': 'SI1000'}
Q_FACTORS = (0.25, 0.5, 1.0, 2.0, 4.0)
MIN_K = 10
GATE_K = 10 ** 9   # Oct 22: no extra q decodes any more (was 5)
TRAIN_CHUNKS = 5
VALIDATION = (('siP', '0.001'), ('siR2', '0.0005'), ('sd6P', '0.001'), ('sd6RA', '0.0005'))


def points():
    """Every (family, p) of the sweep, most relevant first: the band where both families run, then high p, then low p."""
    out = []
    for p in P_GRID:
        for fam in families(p):
            x = float(p)
            band = 0 if 2e-4 <= x <= 3e-3 else (1 if x > 3e-3 else 2)
            out.append((band, abs(math.log(x / 7e-4)), fam, p))
    return [(fam, p) for band, d, fam, p in sorted(out)]
TRAIN_FIRST, HO_FIRST = 140001, 150001


def families(p):
    return ['sd6P', 'siP']   # Oct 22: no-RC only (until Oct 21 the RC family also ran for p <= 3e-3)


def qstr(x):
    return '%.3g' % x


def q0(fam, p):
    qt, pt = TUNED[fam]
    return qt * float(p) / pt


def q_grid(fam, p):
    return [qstr(q0(fam, p) * f) for f in Q_FACTORS]


def target(p):
    x = float(p)
    if x < 5e-4:
        return 1e-5 * (x / 5e-4) ** 2
    if x > 1e-3:
        return 1e-5 * (x / 1e-3) ** 2
    return 1e-5


def onecap_db(p):
    return -10 * math.log10(float(p))
