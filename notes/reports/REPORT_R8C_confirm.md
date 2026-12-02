# R8C3_confirm REPORT (saved by the orchestrator from the agent's final message, Oct 17 ~13:00 PDT)

The REPORT.md write was refused under the subagent rule, so this message is the report. The laptop has been unreachable since about 09:25 PDT, so its NOTES.md copy stops at M4. The cloud NOTES.md has M0 to M11.

All rows follow the new rules. Yield is per attempt with every abort counted. Cuts sit on 0.02 bin edges, so no tie group is split. A failure is $1-F>10^{-6}$. Limits are 90% Poisson. V/out is in R7V's units. SI1000 uses the global rule. All design seeds are held out. Each cell is yield [failures].

## SD6, $p=5\times10^{-4}$

| | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| s8f, 4.0M attempts | 0.660 [34] | 0.656 [12] | 0.654 [4] | 2.97k-2.99k |
| cult $d_1=3$, 82.7M | 0.713 [633] | 0.675 [206] | 0.642 [68] | 7.36k-8.17k |
| cult $d_1=5$, 10.4M | 0.227 [32] | 0.227 [11] | 0.226 [2] | 11.5k |

- Cultivation $d_1=3$ wins the first two rows. Our Ymax of 0.689 is below its $10^{-5}$ yield, so that loss is firm.
- We win $10^{-6}$ by 0.012.
- At its $10^{-6}$ yield of 0.642 we have no failure in 2.57M kept attempts, so $P_{90}=9.0\times10^{-7}$. Cultivation has $8.3\times10^{-7}$ [68], one-sided $p=0.04$.
- At $Y=0.650$ we have $1.9\times10^{-7}$ [1] against $1.9\times10^{-6}$ [128], $p=0.016$. Above $Y=0.656$ cultivation has the lower $P$.

## SD6, $p=2\times10^{-3}$

| | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| s8f, 3.2M | 0.047 [2], $P_{90}=3.5\times10^{-5}$ | 0.009 [0], unresolved | 0.009 [0], unresolved | 23.1k |
| cult $d_1=3$, 6.2M | never reached, min $P=1.47\times10^{-5}$ [5] at $Y=0.033$ | never | never | 72.7k at min |
| cult $d_1=5$, 1.05M | Ymax 0.0028, 2.2k kept, 0 failures | | | 106k |

- Two confident failures at $-71.5$ and $-62.6$ dB set our floor near $1.5\times10^{-5}$. This fits the 3-fault catalyst class growing as $p^3$.
- The 0.065 we saw at 1.8M attempts was a fluctuation.
- At matched yield we tie or lead at low $Y$. At 0.033 we have $1.4\times10^{-5}$ [2] against $1.5\times10^{-5}$ [5]. At 0.047 it is $1.5\times10^{-5}$ [3] against $2.5\times10^{-5}$ [13], $p=0.16$.
- Cultivation leads from $Y=0.08$. At 0.10 it is $9.4\times10^{-5}$ [35] (ours) against $4.8\times10^{-5}$ [44]. At 0.15 it is $8.5\times10^{-4}$ against $1.3\times10^{-4}$.
- Cultivation's Ymax is 0.292 and ours is 0.180.

## SI1000 global, $p=5\times10^{-4}$

R10A2's report was refused too. We ran the design its notes call final: the s10q pass with the flip1-X growth decoder.

| | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| s10q, 2.6M | 0.665 [21] | 0.663 [6] | 0.639 [1] | 3.41k-3.55k |
| cult $d_1=3$, 80.1M | 0.697 [681] | 0.671 [166] | 0.637 [88] | 7.28k-7.96k |
| cult $d_1=5$, 11.8M | 0.186 [23] | 0.186 [3] | 0.186 [3] | 11.8k-11.9k |

- We lose at $10^{-5}$, firmly because Ymax is 0.685. We lose by 0.008 at $3\times10^{-6}$ and tie at $10^{-6}$.
- Confident failures at $-93.5$ and $-58.4$ dB hold $P$ at $6\times10^{-7}$ to $1.6\times10^{-6}$ over $Y$ 0.50 to 0.66. That is the same band as cultivation, and no matched-yield gap is significant.

## SI1000 global, $p=2\times10^{-3}$

This is one 200k chunk, which took 2 h on the shared cloud.

- **s10q:** no failure up to $Y=0.072$, but only 14k kept, so $P_{90}=1.6\times10^{-4}$. It has $1.0\times10^{-4}$ [2] at 0.10 and $2.9\times10^{-4}$ [7] at 0.12. Ymax is 0.179.
- **Cultivation $d_1=3$ (8.0M):** never below $1.8\times10^{-5}$ [7]. It has $7.1\times10^{-5}$ [84] at 0.10 and $9.8\times10^{-5}$ [138] at 0.12. Ymax is 0.272.
- **Cultivation $d_1=5$:** keeps 0.0013 at most.

## Restart-folded view

- **SD6 at $5\times10^{-4}$:** ours 0.699 / 0.696 / 0.693, folded $d_1=3$ 0.786 / 0.745 / 0.709. Folding moves the $10^{-6}$ win to cultivation.
- **s10q:** no catalyst-preparation aborts, so it is unchanged, against 0.755 / 0.727 / 0.691.
- **SD6 at $2\times10^{-3}$:** 0.060 at $10^{-5}$.

## Verdict

- **Qudits:** hold everywhere. We use 128 in the pass and 241 to 266 end to end, against 453 or 461 for cultivation (with R9V's caveats). Volume per output is 2.1 to 2.7 times lower.
- **Yield and fidelity:** not both met at either new $p$.
  - At $5\times10^{-4}$ cultivation $d_1=3$ keeps more at $10^{-5}$ and $3\times10^{-6}$ under both noise models. Our only wins are the SD6 $10^{-6}$ row and SD6 matched-yield $P$ up to $Y=0.65$.
  - At $2\times10^{-3}$ neither side resolves $10^{-5}$. Cultivation has the higher Ymax and the lower $P$ from $Y=0.08$.
- **Against $d_1=5$:** we win everywhere.
- **What limits us:** Ymax near 0.685 at low $p$, and the 3-fault catalyst class at high $p$.

## Runs and state

- **Worker:** never restarted, so every new chunk ran in the cloud with code/crun.py and the same job steps. PIR copies have the @QCAT_ROOT@ prefixes rewritten, and the summaries match the laptop chunks. A cloud core ran these jobs about 3 to 4 times faster than a laptop thread.
- **Shared cores:** R10A2 used part of the two cores until 12:20.
- **New seeds:**
  - s8f: 90035-90049 and 90139-90149.
  - s10q: 90051-90063 and 90151.
  - Cultivation: 91501 and 91521, 4.4M attempts each, $2\times10^{-3}$ $d_1=3$. 91599 was spent on a test.
- **Still queued on the laptop:** s8f s90111-90114 and s90011-90012. Cloud jobs s90135-90138 were never run.
- **Processes:** none of ours are running.

Files are in @QCAT_ROOT@/studies/R8C_confirm:
- NOTES.md
- ana/final_boards.txt
- ana/score_*.json
- code/final.sh
- code/score8c.py
- code/mkjobs10c.py
