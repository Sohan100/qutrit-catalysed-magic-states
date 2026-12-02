"""Forced-fault check of the catalyst 'half-cancel' class: a catalyst Pauli present while some layers act becomes
E^(+-1) by the parity of their controls; a second fault E^-1 after them cancels it in one parity class only, and the
catalyst rule keeps that class, which projects the column on that parity.
    python exp_halfcancel.py <pir> <q> <qutrit>"""
import sys, json
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from force72 import Forcer
pir, q, j = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
Fo = Forcer(pir, q)
cc = Fo.cc_ticks(j)
print('CC ticks of catalyst qutrit', j, cc)
g1 = [t for t, r, c in cc][:6]
g2 = [t for t, r, c in cc][6:]
def idle_before(tick_hi, tick_lo):
    # last TDEP1 line on qutrit j strictly between tick_lo and tick_hi
    for t in range(tick_hi - 1, tick_lo, -1):
        L = Fo.noise_lines('TDEP1', t, j)
        if L:
            return t, L[0]
    return None
def hdep_after(tick):
    L = Fo.noise_lines('HDEP2', tick, j)
    return L[0] if L else None
exps = {}
# full gate 2: X before its first CC on j, X^-1 right after its last CC (HDEP2 of that CC, qutrit part)
b = idle_before(g2[0], g1[-1])
a = hdep_after(g2[-1])
exps['gate2_full'] = [(b[1][0], b[1][1], 1, 0), (a[0], a[1], 0, 0, 2, 0)]
# gate 1, first k layers: X before its first CC, X^-1 in the HDEP2 of its k-th CC
b1 = idle_before(g1[0], 0)
for k in (1, 2, 3, 4, 5, 6):
    a = hdep_after(g1[k - 1])
    exps['gate1_first%d' % k] = [(b1[1][0], b1[1][1], 1, 0), (a[0], a[1], 0, 0, 2, 0)]
# single fault controls: X before gate 1 alone, X^-1 alone
exps['only_first'] = [(b1[1][0], b1[1][1], 1, 0)]
for name, faults in exps.items():
    r = Fo.run(faults, shots=40, seed=7, tag=name)
    print(name, json.dumps({k: v for k, v in r.items() if k not in ('nev',)}), flush=True)
