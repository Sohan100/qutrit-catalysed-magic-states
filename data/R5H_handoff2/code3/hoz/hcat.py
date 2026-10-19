"""Verified cat states for the hand-off (agent G12).

A cat on N = w_src + 15 qubits is prepared by a two-arm CX chain from a root (qubits in chain order 0..N-1) and
verified by a few Z_iZ_j parity checks on disjoint pairs, each on its own ancilla (R, CX cat_i -> anc,
CX cat_j -> anc, M).  The source qubits sit at fixed chain positions (src_pos) between runs of target qubits.  The
check sets were found by local search in a cut model (catsearch/ls_match.py) and are verified at the circuit level by
catcheck.py, which enumerates every combination of at most D-1 faults that passes the verification and checks that
the r cats of one hand-off together cannot break the protocol's fault distance D (catcheck.py explains the bound).
"""
# Keyed by family and the protocol's fault distance D = d_eff of the pass (min of the catalyst's X_L fault count and
# the outer distance, paper Table 1): set 1 (colour [[7,1,3]]_3, Shor d=7) D=3, set 2a ([[19,1,6]]_3, BB d=6) D=6,
# set 2b (5x3 qutrit surface code, d_X=5, BB d=6) D=5.  catcheck.py checks, for k <= D-1 faults in any number of
# cats, sum_i (a_i - k_i) <= |Zbar_src| - D and sum_i (b_i - k_i) <= 8 - D (representative with b_i <= 7).
DESIGNS = {
    'bb6': dict(N=21, src_pos=[0, 4, 8, 12, 16, 20], checks=[(0, 9), (3, 16), (4, 18), (6, 12), (7, 17), (8, 14), (11, 20)],
                root=10, t=5, D=6),
    'bb5': dict(N=21, src_pos=[0, 4, 8, 12, 16, 20], checks=[(0, 18), (2, 8), (4, 14), (5, 12), (6, 17), (10, 20)],
                root=10, t=4, D=5),
    'shor3': dict(N=22, src_pos=[0, 4, 7, 11, 14, 18, 21], checks=[(5, 20)], root=11, t=2, D=3),
    # r = d of the outer code (first version, not used; checked only against the per-cat rule of that version)
    'shor7': dict(N=22, src_pos=[0, 4, 7, 11, 14, 18, 21], checks=[(2, 11), (4, 17), (5, 19), (6, 14), (7, 16), (9, 21), (10, 18)],
                  root=11, t=6, D=7),
}
DESIGNS['bb'] = DESIGNS['bb6']
DESIGNS['shor'] = DESIGNS['shor7']


def chain_steps(N, root):
    """Two-arm chain from `root`: list of steps, each a list of (control, target) chain positions.  The root feeds
    the right arm first, then the left arm; every arm qubit feeds its outer neighbour one step after it is fed."""
    steps = {}
    # right arm root -> root+1 -> ... -> N-1 : step s feeds position root+s
    for s, pos in enumerate(range(root + 1, N), start=1):
        steps.setdefault(s, []).append((pos - 1, pos))
    # left arm root -> root-1 -> ... -> 0 : starts one step later
    for s, pos in enumerate(range(root - 1, -1, -1), start=2):
        steps.setdefault(s, []).append((pos + 1, pos))
    return [steps[s] for s in sorted(steps)]


def verify_schedule(checks):
    """Greedy tick assignment of the 2*len(checks) CX gates (cat -> ancilla k) so that every qubit (cat position or
    ancilla) is used at most once per tick.  Returns a list of ticks, each a list of (cat position, check index)."""
    todo = [(i, k) for k, (a, b) in enumerate(checks) for i in (a, b)]
    # put the busiest cat positions first
    from collections import Counter
    load = Counter(i for i, _ in todo)
    todo.sort(key=lambda e: (-load[e[0]], e[0], e[1]))
    ticks = []
    while todo:
        used_c, used_a, cur, rest = set(), set(), [], []
        for (i, k) in todo:
            if i in used_c or k in used_a:
                rest.append((i, k))
                continue
            used_c.add(i); used_a.add(k); cur.append((i, k))
        ticks.append(cur)
        todo = rest
    return ticks


def cat_length(design):
    d = DESIGNS[design]
    return len(chain_steps(d['N'], d['root'])) + len(verify_schedule(d['checks']))


def emit_cat(c, design, cat_q, anc_q, t_reset, t_ready, t_vreset=None, t_vmeas=None):
    """Place one verified cat into builder `c`.  cat_q: N qubit ids in chain order, anc_q: one id per check.
    t_reset: reset tick of the cat qubits (R, RX on the root).  The chain and the verification CX ticks are placed
    as late as possible so that the last verification CX is at t_ready - 1.  Verification ancillas are reset at
    t_vreset (default t_reset) and measured at t_vmeas (default t_ready).  Returns the verification records."""
    d = DESIGNS[design]
    N, root, checks = d['N'], d['root'], d['checks']
    steps = chain_steps(N, root)
    vt = verify_schedule(checks)
    t0 = t_ready - len(vt) - len(steps)
    assert t0 > t_reset, (t0, t_reset)
    t_vreset = t_reset if t_vreset is None else t_vreset
    t_vmeas = t_ready if t_vmeas is None else t_vmeas
    assert t_vreset < t_ready - len(vt)
    c.op(t_reset, 'R', [cat_q[i] for i in range(N) if i != root])
    c.op(t_reset, 'RX', [cat_q[root]])
    c.op(t_vreset, 'R', list(anc_q))
    for s, st in enumerate(steps):
        c.op(t0 + s, 'CX', [x for (a, b) in st for x in (cat_q[a], cat_q[b])])
    tv = t0 + len(steps)
    for s, st in enumerate(vt):
        c.op(tv + s, 'CX', [x for (i, k) in st for x in (cat_q[i], anc_q[k])])
    recs = c.op(t_vmeas, 'M', list(anc_q))
    return list(recs)
