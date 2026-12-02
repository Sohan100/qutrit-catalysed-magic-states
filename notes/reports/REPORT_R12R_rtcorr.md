# R12R + R12R2 REPORT (saved by the orchestrator from R12R2's final message, Oct 18 ~05:25 PDT)

SD6 at 5e-4 now beats cultivation $d_1 = 3$ at all three targets on held-out seeds, so the stop condition is met. It took a second round. The first adopted design still lost 1e-5 by 0.008. All rows follow the new rules. Notes M0 to M24 are in @QCAT_ROOT@/studies/R12R_rtcorr/NOTES.md. The laptop never connected, and no process is running.

## SF0 safety and the cap

- Under SI1000, SF0 has the same two-fault class as SD6. A copy stuck for its last use plus an $X^2$ on a completing catalyst qutrit gives $F = 0$ at 56-102 dB. It happens about 1e-8 per attempt at 1e-3.
- We cap the SF0 rows' growth score at 53 dB at every p and noise model. Under SI1000 the 1e-6 cut lies above 53 dB, so the cap keeps SF0 rows out of that row.
- At SD6 the class is about 17 times more common, because s8f copies serve one column per reset. Our 3M-pair searches give 1.7e-7 per attempt at 5e-4 and 2.2e-7 at 1e-3.
- The SD6 cuts sit at 38-45 dB, so the cap leaves SF0 rows in every row there. At 5e-4 the class takes 2.5%, 8% and 25% of the three budgets. One such failure appeared in the final SD6 held-out run and is counted.

## Catalyst correction

- **X-type correction** is ruled out. Each corrected row has a 1-3% chance of completing an X logical.
- **RC-2** corrects only the two-check syndromes. Census and random pairs are clean, but RC rows fail 12 to 80 times more often per row at high scores.
  - For task 3 we ran RC-2 at SI1000 1e-3 on 1.0M held-out attempts (108001-108005). PC + RC-2 + SF0 gives 0.4426 k4 / 0.3671 k1 / 0.3362 k0.
  - At every matched yield it fails more often than PC + SF0 (p 0.88-0.95 for RC-2 being lower). Its RC rows add about 9e-6 per attempt above 30 dB.
  - So RC-2 runs only at 5e-4.
- **RC-A** corrects every Z syndrome. In targeted pairs, every RC failure above 27 dB follows a correction on a one-check qutrit of a mixed X/Z data error. Five of them sit at 45-55 dB, about 1e-6 per attempt, so RC-A is rejected on its own.
- **RC-A with one-check rows capped at 33 dB** ($-10\log_{10} p$ at 5e-4) has no targeted failure above 33 dB. Its census is clean, and random pairs show no RC failure above 13 dB. We fixed this rule before its held-out run.
- Our first RC-A analysis misread rows after the weight-2 real-time aborts. We fixed it. RC-2 and PI numbers were not affected.

## SD6 5e-4

- **Why PI failed.** A fault in the second preparation cycle changes a Z-check value. Either a readout flip sets a wrong gauge, or a mixed fault leaves a Z that PC misses. One more fault then completes a logical, with $F = 0$ at 23 and 32 dB.
- **The guard.** PIG aborts on any Z-check change between the cycles. PIG0 keeps such a row only when every later catalyst detector stays silent. With either guard, a wrong gauge needs two preparation faults, as with CPREP. No PIG0 row failed in census, random or targeted pairs.
- **s10q built with SD6 noise** reaches Ymax 0.667 against 0.726 for s8f. It has 19% more catalyst faults and 14.7% copy flags, and RC-2 cannot follow two of its cycles without an extra tick. We dropped it.
- **Round 1** used RC-2 + PIG0 + PC + SF0 on 110001-110030: 0.7049 k54 / 0.6987 k14 / 0.6896 k5. It lost 1e-5.
- **Round 2** used RC-A + cap + PIG0 + PC + SF0 on 110031-110060 and wins all three rows. Matched yields against cultivation:
  - At Y 0.7126: 4.9e-6 against 1.1e-5, p 5e-7.
  - At Y 0.6752: 1.1e-6 against 3.0e-6, p 0.004.
  - At Y 0.6424: 2.6e-7 against 8.3e-7, p 0.048.
- Against the old s8f, p is 8e-12 at Y 0.6596. RC-2 keeps more yield at 3e-6 and 1e-6, and RC-A + cap keeps more at 1e-5.

## SD6 1e-3

PI + PC with PIG0 + SF0 and no RC (110501-110516) keeps the win.
- At Y 0.3991 we have 4.9e-6 against 1.0e-5 for s8f, p 0.03.
- At Y 0.35 we have 3.4e-6 against 5.0e-6 for cultivation, p 0.12.
- The 3e-6 row, 0.3499, sits below s8f's 0.3699 because of one outer-code failure at 62.7 dB. At matched yield the rates there are equal.

## Final boards

Yield per attempt at P ≤ 1e-5, 3e-6 and 1e-6, with failure counts and the P90 at 1e-6. Every row applies the SF0 cap at 53 dB. The circuit depends on p: RC is used only at 5e-4.

| setting | design, held-out attempts | 1e-5 | 3e-6 | 1e-6 | V/out | cultivation $d_1=3$ |
|---|---|---|---|---|---|---|
| SI1000 1e-3 | PC + SF0, 5.0M | 0.4300 k24 | 0.3906 k6 | 0.3555 k2, P90 3.0e-6 | 4.7k-5.6k | 0.411 / 0.292 / none |
| SI1000 5e-4 | PC + RC-2 + SF0, 6.0M | 0.6998 k53 | 0.6939 k15 | 0.6530 k4, P90 2.0e-6 | 3.3k-3.5k | 0.6971 / 0.6710 / 0.6373 |
| SD6 1e-3 | PIG0 + PC + SF0, 3.2M | 0.4356 k15 | 0.3499 k3 | 0.2881 k1, P90 4.2e-6 | 4.1k-6.3k | 0.395 / none / none |
| SD6 5e-4 | RC-A + cap + PIG0 + PC + SF0, 6.0M | 0.7231 k56 | 0.6853 k11 | 0.6743 k4, P90 2.0e-6 | 3.0k-3.2k | 0.7126 / 0.6752 / 0.6424 |

- **Qudits.** We use 128 in the pass and 241 or 266 end to end, against 453 or 461 qubits for cultivation. Our V/out is 2.0 to 2.6 times lower.
- **P90.** It is 1.5e-5 at the 1e-5 row in all four settings. Every row wins on point estimates, but none of our P90s is below its target, and the same is true for cultivation.
- **Matched yield at SI1000.** The p values are 0.012 and 0.025 at 1e-3, at Y 0.411 and 0.292. At 5e-4 they are 5e-5, 0.028 and 0.012.
- **Restart-folded view.** Our yields barely move. At SD6 5e-4 they become 0.739 / 0.700 / 0.689. Cultivation folds to:
  - SI1000 1e-3: 0.483 / 0.342
  - SI1000 5e-4: 0.755 / 0.727 / 0.691
  - SD6 1e-3: 0.481 at 1e-5
  - SD6 5e-4: 0.786 / 0.745 / 0.709
- In that folded view we lose every 1e-5 row and all three rows at 5e-4. We keep 3e-6 and 1e-6 at 1e-3.

Worth saving to memory:
- SD6 5e-4 needs RC-A with the 33 dB one-check cap.
- The SF0 cap is a uniform 53 dB.
- RC is used only at 5e-4.

Everything is in @QCAT_ROOT@/studies/R12R_rtcorr:
- data/sd6/board_*.txt and data/sd6/hist_*.json
- pir/s8fP2IRA, pir/s8fP2IR2, pir/s8fP2I_0.001
- code/prepgate.py, which holds PIG0 and the one-check cap
- code/sd6chk.sh, code/mklocs_sc.py, code/rcdens.py
