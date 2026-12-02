# How we compare with cultivation

The goal is to beat Gidney, Shutty and Jones's magic state cultivation on three things at once: higher output fidelity,
comparable or better yield, and fewer qubits plus qutrits than the qubits cultivation uses. Every comparison follows
these rules, fixed by the R9V verification on Oct 12 2026 ([`../notes/reports/REPORT_R9V_verify.md`](../notes/reports/REPORT_R9V_verify.md)).

1. Exact T everywhere: no Clifford stand-ins, on either side.
2. SI1000 uses GSJ's global resonator rule: every idle qudit pays $2p$ in any tick that holds a measurement or reset
   anywhere. Our circuits are built with `resonator='global'`.
3. Yield is per attempt, and every abort counts on both sides. The restart-folded yield, with cultivation's injection
   aborts folded the same way, is only a second view.
4. Cuts are tie-safe, at bin edges.
5. A failure is $1-F>10^{-6}$ from the exact engine record. $P$ is the mean $1-F$ of the kept attempts. Limits are 90%
   one-sided Poisson limits (`src/shared/c25/dmc/dmc_lib.py`); a point with no failure is reported as $2.303/N$, an
   upper limit, not a value.
6. Volume per output is counted in R7V's units, qudit-rounds per output state.
7. Decision rows come from held-out seeds only. A design passes zero mode, the single-fault census of every adopted
   arm, the random pair test, the targeted copy-catalyst pair test and, where it keeps flagged rows, the stuck-copy
   search before its held-out run.
8. Seeds are never reused. Every study keeps a ledger (`seeds*.txt`), and new work takes seeds above every ledger.

Below about $p=10^{-4}$ direct sampling cannot reach the infidelities of either protocol. There we use fault-order
runs, the engine's strat mode. Every attempt has exactly $k$ pass faults, and $P(p)=\sum_kP(k;p)\,s_k/\sum_kP(k;p)\,a_k$ with the exact
probability $P(k;p)$ of $k$ faults from the circuit's rate list
([`../studies/ORCH/cc/sweep/strat`](../studies/ORCH/cc/sweep/strat), [`../notes/CC_NOTES.md`](../notes/CC_NOTES.md)).
