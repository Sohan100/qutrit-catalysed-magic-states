# R11Y_yield REPORT (saved by the orchestrator from the agent's final message, Oct 17 ~19:40 PDT)

We beat cultivation d1 = 3 at all three targets under SI1000 at p = 1e-3, per attempt and end to end with growth into 11x11. Two changes did it, and neither adds qudits:
- **PC** corrects a catalyst Z error seen in both preparation cycles.
- **SF0** keeps flagged attempts whose catalyst stays silent.

At 5e-4 under SI1000 we now win 3e-6 and 1e-6 but still lose 1e-5 by 0.010. No SD6 change passed its checks. Decision rows use held-out seeds only. Failures are 1 - F > 1e-6 from the exact engine record, and the limits are 90% Poisson.

**What rejects attempts** (SI1000 1e-3, training seed 103001, engine run without aborts)
- **Copy flags, 21.1% of attempts.** Each reused copy fires in about 4.3%, mostly from idling through measurement and reset ticks. About 90% of flagged attempts also fail the catalyst rule.
- **Early persistent catalyst errors, 40.0%** (26.1% unflagged, 13.9% flagged). An error that lives through a gate's layers measures Zbar, so only a real-time correction could save these attempts. Most carry both error types (Z only 6.4%, X only 5.8%).
- **Changed Z checks between the two preparation cycles, 8.4%.** 70% of these attempts end early persistent, which points to a gauge set from a wrong readout.
- **C candidates, 13.5%**, of which C recovers 3.2%. A clean final syndrome with λ ≠ 1 takes another 3.3%.
- **At 5e-4, SI1000:** flags fire in 11.2% and early persistent errors take 22%.
- **At 5e-4, SD6 s8f:** CPREP aborts take 5.7%, flags 8.4% and early persistent errors 14.2%.

**Candidates and verdicts**
1. **SF1** (flagged attempts under the production rule, with the flag bits cleared for the decoders) adds 2.2% Ymax. Rejected. A single fault fails in the census (HDEP2 after the CC of copy p1_c2 on cat.d7, F = 0 at 13.4 dB), and both pair tests fail too.
2. **SF0** keeps flagged attempts only when every catalyst detector is silent.
   - Adopted for SI1000. The census (775 rows), random pairs (60k + 600k) and targeted copy-catalyst pairs (60k + 300k) are clean.
   - Rejected for SD6 after one held-out failure at 107 dB (F = 0, flag of p0_c1 plus check o_x22). Our pair search did not reproduce it.
3. **PC** is an RTDEC at t23 that applies its correction inside the existing t25 TZ/TZI tick, so the noise does not change.
   - The X-check records need the negated sign in the lookup table.
   - It adds 0.84% production at 1e-3.
   - The pass-level census of all 119,730 accepted rows is clean, and so are the growth census of the PC rows and both pair tests. Adopted.
   - PC changes the engine's per-shot random draws, so every PC row comes from fresh runs.
4. **Summed-probability score** in place of the min gap: no gain.
5. **C with one residual deviation** recovers 1.4% more rows but brings two F = 1/2 failures at 53 and 46 dB. Rejected.
6. **Other preparation changes.** A single-cycle correction gave +0.10%. Three cycles with majority votes gave nothing and added 11 ticks. Both rejected.
7. **SFp** (SF0, but preparation detectors may fire) passes its checks and adds 0.002. Reported, not adopted.
8. **SD6, information-only preparation** fails the targeted pairs. Two failures at 23 and 32 dB each came from a wrongly set gauge plus one fault. Keeping only the preparation rows PC corrects (PC-lite) gives +0.003 at 1e-5, which is not significant.

**Scoreboard** (yield at P ≤ 1e-5 / 3e-6 / 1e-6, with failures k and P90)

SI1000 1e-3, held-out 104002-104029 (25 chunks, 5.0M attempts):

| | 1e-5 | 3e-6 | 1e-6 | V/out |
|---|---|---|---|---|
| PC + SF0 | 0.4300 (k24, 1.5e-5) | 0.3906 (k6, 5.4e-6) | 0.3661 (k2, 2.9e-6) | 4.7k / 5.1k / 5.5k |
| PC alone | 0.4178 (k23) | 0.3795 (k6) | 0.3555 (k2) | |
| current, 1.8M | 0.4016 (k8) | 0.3456 (k2) | 0.2290 (k0) | 4.9k / 5.7k / 8.6k |
| cultivation d1 = 3 | 0.411 (k44) | 0.292 (k11) | none | 9.3k at 1e-5 |

- **Against the current design.** At Y 0.411 our P is 3.8e-6 (k9) against 1.18e-5 (k10), conditional binomial p 0.014. At Y 0.42 p is 9e-5.
- **Against cultivation.** At Y 0.411 we have 3.8e-6 against about 1.0e-5 (k44), p 0.012. At Y 0.292 we have k0 in 1.46M kept attempts (P90 1.6e-6) against about 3.0e-6 (k11), p 0.025. Cultivation's kept counts are derived from its k and P.
- **Restart-folded view.** We have no early aborts, so our yields stay the same. Cultivation folds to 0.483 at 1e-5 and about 0.342 at 3e-6, so in that view we lose 1e-5 and win the other two.
- **Limits.** Our 1e-6 point is not confirmed at 90%. Among 64,277 SF0 rows, one failure sits above the 1e-5 cut (42.5 dB): a near tie in the pass that the growth decoder turned into a confident wrong answer.

SI1000 5e-4, held-out 106501-106506 (1.2M attempts):

| | 1e-5 | 3e-6 | 1e-6 | V/out |
|---|---|---|---|---|
| PC + SF0 | 0.6871 (k10, 1.9e-5) | 0.6824 (k2, 6.5e-6) | 0.6585 (k0, 2.9e-6) | 3.3k-3.5k |
| current (R8C3, 2.6M) | 0.6651 (k21) | 0.6628 (k6) | 0.6388 (k1) | 3.4k-3.6k |
| cultivation d1 = 3 | 0.6971 (k681) | 0.6710 (k166) | 0.6373 (k88) | 7.3k-8.0k |

- At Y 0.6651 we have 1.3e-6 (k1) against the current design's 9.1e-6 (k20), p 0.004.
- At Y 0.6710 we have 1.2e-6 (k1) against cultivation's 3.2e-6 (k227), p 0.15.
- In the restart-folded view cultivation folds to 0.755 / 0.727 / 0.691.

SD6 5e-4, held-out 105501-105508 (1.6M attempts), PC-lite:

| | 1e-5 | 3e-6 | 1e-6 |
|---|---|---|---|
| PC-lite | 0.6628 (k13) | 0.6556 (k3) | 0.6548 (k1) |
| s8f (current) | 0.6596 | 0.6561 | 0.6539 |
| cultivation d1 = 3 | 0.7126 | 0.6752 | 0.6424 |

We did not touch SD6 at 1e-3. Qudits stay at 128 in the pass and 241 or 266 end to end.

**What is left**
- **Early persistent errors** need a real-time catalyst correction with its own posterior. Z-type corrections are safe, because a wrong one becomes Zhat_L and λ catches it. X-type corrections can complete Xhat_L from a weight-2 error, because the catalyst only has distance 3.
- **Copy flags** would fire less often if the reused copies were flagged and reset inside existing measurement and reset ticks.

The laptop was unreachable, so the notes live only in the cloud, and no process is left running. Everything is in @QCAT_ROOT@/studies/R11Y_yield:
- NOTES.md
- pir/s10qP2 and pir/s10qP2_5 (the PC circuits)
- code/qrun11P.sh, code/qrunG.sh, code/mkunion.py, code/hoF.sh, code/mkhistF.py, code/cand11.py
- data/score_1e3.txt
- data/final_scoreboard.json
