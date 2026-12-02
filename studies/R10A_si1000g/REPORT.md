# R10A2_si1000g REPORT (saved by the orchestrator from the agent's final message, Oct 17 ~12:00 PDT)

R10A2_si1000g report. Writing REPORT.md was refused, so the full text is below. The working notes are in @QCAT_ROOT@/studies/R10A_si1000g/NOTES.md. The laptop copy at @QCAT_ROOT@/studies/R10A_si1000g/NOTES.md stops at 08:28 PDT, because the laptop lost its bridge connection at about 09:07.

We did not beat cultivation d1 = 3 at all three targets. With one decoder fix, R10A's s10q keeps 0.402 at 1e-5, 0.346 at 3e-6 and 0.229 at 1e-6 on 1.6M fresh held-out attempts. Cultivation keeps 0.411, 0.292 and nothing. So we lose 1e-5 by 0.009 and win 3e-6. The 1e-6 point has no failures, but its 90% limit is 6.3e-6, so it is not confirmed. The laptop worker never restarted after the pause, so every new run used two cloud cores shared with R8C3.

## Tick profile (SI1000, global rule, p = 1e-3)

| design | MR ticks | 2p locations | outer data | catalyst data | copies | ticks without the outer code |
|---|---|---|---|---|---|---|
| s7fg | 24 | 1063 | 756 | 132 | 63 | 8 (261 locations) |
| s10q | 17 | 780 | 661 | 84 | 33 | 1 (final, 49) |
| s10e4 | 13 | 572 | 477 | 66 | 27 | 1 |
| s10f4 | 14 | 634 | 525 | 75 | 32 | 0 |

In s7fg these ticks are the catalyst preparation reset (13 idle qudits pay 2p), five cycle ticks (25 to 29 each), the cb and copy-flag readout (58) and the final TMX (49). Per-tick lists are in data/mr_*.json. s10q puts every cycle into an outer round's reset and measurement ticks, and the final TMX shares a tick with the flags. What remains is the outer code's own rounds. Expected faults per attempt drop from 1.59 to 1.32 on the catalyst and from 0.25 to 0.21 on the copies.

## Where the yield went

With the ideal final round, s10q keeps 0.423 / 0.382 / 0.365. Grown into 11x11 it kept 0.352 / 0.189 / 0.189. A growth from a clean patch has no failure above a 40 dB gap in 1M shots per sector, so the loss is at the hand-over. About 1.7% of accepted passes end in a near tie. The split decoder tried hand-over values only where a defect showed. One growth measurement error elsewhere hid the true hand-over, and the near tie became a confident wrong answer. Forced to the true hand-over, a 66.9 dB failure fell to 5.1 dB.

## Candidates and verdicts

1. **p1**, one noisy 7x7 round before the growth. On the same 1M pass shots, failures at Y 0.30 / 0.35 / 0.40 went from 2 / 4 / 8 to 3 / 4 / 9. Rejected.
2. **Fewer catalyst cycles** (s10e4 runs a cycle every 4 layers, s10f4 adds fin_sync). Ymax rose to 0.500 and 0.492 from 0.444. Both admit a confident F = 0.5 class (s10e4 at Y 0.048, s10f4 at est 2.3e-7). Targeted copy-catalyst pairs on s10f4 give 2-fault F = 0.5 failures at est 4.6e-5. Rejected because the fault distance breaks.
3. **fin_sync** (s10f), a full outer round in lockstep with the last catalyst cycle. Ymax 0.440 and one more MR tick. Dropped after p1 showed an extra round before the growth does not help.
4. **flip1-X**, adopted. The X-sector split decoder also tries every single flip of the hand-over. On identical samples the four confident X failures fall from 44 to 67 dB to 4.9, 7.1, 30.5 and 41.2 dB. No circuit changes, and the growth decode takes about 3x longer. Flips in the Z sector changed nothing.
   - Single-fault census (171,554 rows): clean.
   - Random pair test (60k): clean.
   - Targeted copy-catalyst pairs (20k): one 2-fault near tie at 4.4 dB, which no cut keeps.

## Scoreboard (per attempt, end to end, 11x11)

| | 1e-5 | 3e-6 | 1e-6 | V/out | qudits |
|---|---|---|---|---|---|
| s10q + flip1-X, fresh 1.6M | 0.402 (k7) | 0.346 (k2) | 0.229 (k0) | 4.9k / 5.7k / 8.6k | 128, 241 or 266 |
| s10q, base decoder, 1M | 0.352 (k4) | 0.189 (k0) | 0.189 (k0) | 5.6k / 10.5k / 10.5k | same |
| s7fg (R9V, 600k) | 0.275 (k1) | at most 0.25 | about 0.20 | 5.6k / 6.6k / 8.4k | same |
| cultivation d1 = 3 | 0.411 | 0.292 | none | | 15, 454 |
| cultivation d1 = 5 | 0.033 | 0.032 | 0.031 | | 42, 463 |

R9V put cultivation d1 = 3 at 1.7 to 2 times s7fg's volume. We do not have its exact V/out.

- **Failure probability at matched yield:**
  - 1.8e-6 at Y 0.258 (cultivation's floor is 2.54e-6 there)
  - 1.6e-6 at Y 0.292 (cultivation 3e-6)
  - 1.2e-5 at Y 0.411 (cultivation 1e-5)
- **Against s7fg at Y 0.297:** 1 failure in 476k kept against 5 in 178k. Conditional binomial p = 0.007.
- **Against the base decoder:** the failure rate at Y 0.40 drops from 2.0e-5 to 9.4e-6. The two runs are on different seeds, and the drop is not significant (p = 0.12).
- **Restart-folded view:** s10q has no preparation aborts, so our yields stay the same. Cultivation folds to 0.483 at 1e-5, and to about 0.34 at 3e-6 if we scale it the same way. In that view we lose 1e-5 clearly and tie at 3e-6.

## What is left

Of the eight failures above 40 dB in the 1.6M, six are passes that the ideal-round decoder also gets wrong. The growth only makes them look more certain.

To win at 1e-5 we need about 2.5% more yield at the same failure rate. The cycle cut cannot provide it, because it broke the distance. Copy flags reject 21% of attempts and the catalyst rule 34%, so those are the places to look.

These jobs are waiting for the laptop worker:
- In the queue: paired flip1-X re-decodes of the base growth on 101001-101005, and fresh chunks 101006-101008 decoded both ways.
- In jobs/hold_R10A: three SD6 s8f re-decodes with flip1-X, and one job with flips in both sectors.

Files are in @QCAT_ROOT@/studies/R10A_si1000g:
- code/stack10, with zsplit10.py (the flip1 decoder, switched on by env STACK_FLIP1)
- code/build11.py (fin_sync)
- code/mrprof.py
- code/budget.py
- code/pair10.sh
- code/hist10.py
- code/score10.py
- data/hist_s10qc_flip1x_heldout.json
- data/mr_*.json
