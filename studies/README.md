# Studies

One folder per study, in the order the rounds ran. A study folder holds its code (`code*/`), its circuits (`pir/`),
the small summaries its boards read (`data/`, `tab/`, `ana/`) and, where one survives, `REPORT.md` and `NOTES.md`.
The reports of rounds 2 to 6 were lost when the cloud workspace was reset between Oct 12 and Oct 17 2026, and
[`../notes/GOAL.md`](../notes/GOAL.md) holds what was rebuilt from the session transcript. Raw run outputs are not in
the repository, and [`../docs/data.md`](../docs/data.md) says where they are.

The current designs come from R10A, R11Y and R12R, and [`ORCH/cc`](ORCH/cc) holds everything run since the hand-off
to the physics cluster on Oct 19: the held-out pools, the sweep in $p$ and the fault-order runs.

## Rounds 2 to 3: decoders for the code sets

| folder | what it did |
|---|---|
| [`A_growth3`](A_growth3) | Z-sector decoder candidates for the pass plus growth of set 3, paired against production on the same shots |
| [`B_handoff2`](B_handoff2) | joint decoder of the set-2 (BB) pass and its hand-off source rounds, and the joint-X rule |
| [`C_catrule`](C_catrule) | the C recovery stage: a qutrit-side posterior for shots the hard catalyst rule TL2 rejects |
| [`D_outer`](D_outer) | XZ_hyb, a correlated decoder of the outer code. Only the laptop driver survives |
| [`E_protocol`](E_protocol) | protocol builds of the set-3b designs dev17l, dev18j, dev22j and dev22q |
| [`R2I_compact`](R2I_compact) | ablation of the compact set-3b stack, pass alone and with growth, and the stage pipeline (`stage_impl`) |
| [`R2J_steane`](R2J_steane) | catalyst posterior for the Steane-measured catalysts of set 2a |
| [`R2K_set2b`](R2K_set2b) | set 2b: the 5x3 qutrit surface catalyst on the BB code, with the hand-off into 15x15 |
| [`R2L_growth`](R2L_growth) | growth variants for set 3 in `growthv.py`, with the off2d placement the final designs use |
| [`R2M_deep`](R2M_deep) | the deep set-3b designs with the candidate Z-sector decoder |
| [`R3G_gapcap`](R3G_gapcap) | caps on the joint growth key by the pass-part gaps |
| [`R3H_harvest`](R3H_harvest) | pooled tables for the compact set-3b designs and the laptop queue keeper |
| [`R3P_posterior`](R3P_posterior) | Steane catalyst posterior, version 5 |

## Rounds 4 to 6: the code sets head to head

| folder | what it did |
|---|---|
| [`R4H_handoff`](R4H_handoff) | gauge-checked single-fault Z rule for the BB hand-off |
| [`R4S_set2a`](R4S_set2a) | set 2a, the QR [[19,1,6]]_3 catalyst on the BB code: single-fault census and pools |
| [`R4V_verify`](R4V_verify) | verification of the correlated outer decoder and the deep designs' held-out arms |
| [`R5C_campaign`](R5C_campaign) | the production campaign, and the exact-T cultivation sampler (`cult/`) every later comparison uses |
| [`R5F_fix`](R5F_fix) | checks and repairs of the campaign queue, laptop against cloud cultivation chunks |
| [`R5G_set3a`](R5G_set3a) | set 3a, the Golay catalyst on the 9x7 surface code, with growth into 15x15 |
| [`R5H_handoff2`](R5H_handoff2) | the adopted BB hand-off and its full-model safety check |
| [`R5K_set2swap`](R5K_set2swap) | moving the set-2 campaign to the adopted hand-off |
| [`R6A_decide`](R6A_decide) | calibration of the adopted set-3 stack on the campaign's $p=10^{-3}$ chunks |
| [`R6S_set2a`](R6S_set2a) | set 2a again: single-fault census and a chain test of its pass |

## Rounds 7 to 9: designing set 3b

| folder | what it did |
|---|---|
| [`R7D_design`](R7D_design) | the compact design, dev17l with L6 and the restart, grown into 11x11, against cultivation |
| [`R7F_lowP`](R7F_lowP) | low-P estimates of the deep designs by fault class |
| [`R7H_transients`](R7H_transients) | hidden catalyst transients and the doubled in-gate check (dh) |
| [`R7V_cultvol`](R7V_cultvol) | cultivation volume per attempt, in the units every volume figure uses |
| [`R8C_confirm`](R8C_confirm) | confirmation runs and the cultivation reference curves (`data/cult/c3_*.json`) |
| [`R8G_growth`](R8G_growth) | an exact low-P estimator for the growth stage |
| [`R8S_sd6`](R8S_sd6) | s8f, the SD6 design: compressed catalyst schedule, flagged copies |
| [`R9D_deep`](R9D_deep) | porting R8S's knobs and dh to the deep designs |
| [`R9L_certify`](R9L_certify) | certifying the SI1000 lead at 90%, paused when R9V changed the rules |
| [`R9V_verify`](R9V_verify) | independent re-derivation of the scoreboard; set the comparison rules ([`../docs/comparison-rules.md`](../docs/comparison-rules.md)) |

## Rounds 10 to 12: the final designs

| folder | what it did |
|---|---|
| [`R10A_si1000g`](R10A_si1000g) | s10q, the SI1000 design under GSJ's global resonator rule, and the flip-X growth decoder |
| [`R11Y_yield`](R11Y_yield) | PC, a Z correction after catalyst preparation, and SF0, which keeps flagged rows when the catalyst is silent |
| [`R12R_rtcorr`](R12R_rtcorr) | the real-time catalyst corrections RC-2 and RC-A, PIG0, the SF0 cap, the final SD6 circuits and the chunk pipeline (`code/rcloop.sh`) |
| [`R11C_catcorr`](R11C_catcorr) | s8c and s8L correct the catalyst instead of only detecting its errors. The yield falls at every target, 0.39 to 0.12 at $P\le10^{-5}$ for SD6 $10^{-3}$ |

## After the hand-off to the physics cluster

| folder | what it did |
|---|---|
| [`ORCH/cc`](ORCH/cc) | held-out pools of 30M attempts per final design, boards and figures (`figs/`) |
| [`ORCH/cc/sweep`](ORCH/cc/sweep) | the sweep in $p$ from $10^{-7}$ to $10^{-2}$, cultivation at every point, and the fault-order runs (`strat/`) |
| [`ORCH/cluster`](ORCH/cluster) | the first cluster batch of Oct 17, kept as it ran |
| [`LADDER`](LADDER) | how the code knobs move yield and the fidelity floor, with a rule that predicts both |
| [`BB`](BB) | the protocol made natively in BB codes: memory baselines, a decoder study, and the [[72,12,6]] pass |
