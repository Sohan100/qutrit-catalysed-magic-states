# Decoder benchmark for BB codes under circuit-level noise

## Answer

For our use, the best decoder we can run on CPUs at Monte Carlo speed is GARI-NMS with 8 ensemble members, which decodes the full detector error model (both detector bases) jointly. For large runs at low $p$, putting Relay-BP-5 in front of it and sending only the least converged 10% of shots to GARI-NMS-8 keeps most of the gain at a third of the cost. For post-selection, the best confidence score is the forced logical gap computed with Tesseract. Joint Tesseract, meaning Tesseract on the full detector error model, is more accurate than GARI-NMS but costs about 50 times more, so we keep it as the accuracy reference.

The evidence, all on shared shots:

- GARI-NMS beats every split decoder wherever failures are not intrinsic. Against Relay-BP-5, the best split decoder, GARI-NMS-8 has 0.23 times the block failures at $[[72,12,6]]$ SD6 $p=10^{-3}$ (8 against 35 on 200,000 shots, $p_{\rm binom}=5\times10^{-7}$), 0.27 times at SD6 $2\times10^{-3}$ (42 against 157 on 60,000), 0.55 times at SI1000 $10^{-3}$ (47 against 85 on 60,000), 0.39 times at SI1000 $2\times10^{-3}$ (209 against 534 on 30,000), and 0.16 times on the gross code at SD6 $4\times10^{-3}$ (9 against 55 on 8,000, $p_{\rm binom}=3\times10^{-10}$). The 24-member version gives 0.32 at SD6 $3\times10^{-3}$, and the X-basis check gives 0.36. Logical-0 failures drop by similar factors.
- At $p=5\times10^{-4}$ on $[[72,12,6]]$ the decoders stop mattering. Under SI1000, GARI-NMS-8 and Relay-BP-5 fail on the same 7 of 30,000 shots (6 in common), and Relay-BP-5, Relay-BP-1, Tesseract and BP-OSD-CS10 are within noise of each other on 240,000 shots. Under SD6 every decoder except BP-LSD-0 (14) logs at most 8 failures in 300,000 shots, and GARI-NMS-8 none in 30,000. Only BP-LSD-0 is still clearly worse.
- The gain comes from joint decoding. Relay-BP-5 already sits at the exact most likely error of the split problem (an exact ILP agreed with it on most failure shots it decoded), and Tesseract on the split problem removes at most 17% of its failures, and none at $p=10^{-3}$. Joint decoding uses the other basis' detectors to identify Y and correlated two-qubit faults, and that is where the remaining errors go. At $[[72,12,6]]$ SD6 $p=2\times10^{-3}$, joint Tesseract fails on 14 of the 60,000 shots where Relay-BP-5 fails on 157 and GARI-NMS on 41.
- Eight members are enough. GARI-NMS-8 matched the 24 and 48 member ensembles within one or two failures at every point where we ran both, at 2.5 to 6.5 times lower cost.
- GARI-NMS-8 is affordable. It costs 18 ms per shot at $[[72,12,6]]$ SD6 $p=2\times10^{-3}$ against 6 ms for Relay-BP-5, and 0.42 s against 0.23 s on gross at SD6 $4\times10^{-3}$. One GARI call decodes the whole joint problem, while a split decoder needs one call per sector. The Relay-BP-5 first stage with GARI-NMS-8 on the 10% of shots with the most Relay-BP-5 iterations has 10 failures against 8 for GARI-NMS-8 alone at $[[72,12,6]]$ SD6 $p=10^{-3}$, at 4.0 ms per shot instead of 10.6 ms.
- With post-selection on the Tesseract forced gap, rejecting 1% of shots at $[[72,12,6]]$ SD6 $p=2\times10^{-3}$ leaves 3 to 6 logical-0 failures out of 60,000 for every decoder except BP-LSD-0 (9), down from 82 for Relay-BP-5 and 21 for GARI-NMS. At lower rejection, and at SI1000 $p=2\times10^{-3}$ where logical-0 failures are six times more frequent, the base decoder still matters. There GARI-NMS keeps 68 logical-0 failures at 1% rejection against 157 for Relay-BP-5.

The other decoders rank as follows, by their paired block-failure ratio to Relay-BP-5 at the $[[72,12,6]]$ points with $p \ge 10^{-3}$ and at the gross points with failures.

| Decoder | Ratio on $[[72,12,6]]$ | Ratio on gross |
|---|---|---|
| Tesseract, split DEM | 0.83 to 1.08 | 0.58 at SD6 $4\times10^{-3}$ |
| beam64 | 1.14 to 1.22 | 1.05 |
| beam8 | 1.18 | not run |
| Relay-BP-1 | 1.17 to 1.37 | 1.25 |
| BP-OSD-CS10 | 1.27 to 1.39 | 3.3 to 5.3 |
| BP-LSD-0 | 2.0 to 2.4 | 10.7 to 21 |

The published Relay-BP interval for $[[72,12,6]]$, $[-0.19, 0.26]$, beat the gross interval on that code by 1.16 to 1.17 times.

Some questions stay open. At $p \le 2\times10^{-3}$ on gross no decoder except BP-OSD-CS10 and BP-LSD-0 logged more than 4 failures, so those rows are bounds, and the gross ranking rests on the $p=4\times10^{-3}$ point. The joint references ran at one point only. The forced gap is too slow to compute on every shot of a $10^6$-shot run.

## Hard-decision results

Each table covers one point. The per-round rate is for block failure, with its 95% Wilson interval and the failure count. The paired ratio divides a decoder's block failures by Relay-BP-5's on the blocks both decoded, followed by the counts of shots only that decoder failed and only Relay-BP-5 failed, and the two-sided exact binomial p-value on those discordant shots. A ratio below 1 means fewer failures than Relay-BP-5. Rows with no failures give the 95% upper bound. Decoders ran on different numbers of blocks of the same shot files, so totals differ between rows, but each paired ratio uses only shared blocks. results.csv holds the same numbers with more columns, paired.csv the paired counts.

![Block logical error per round](fig_ler.png)

**[[72,12,6]] SD6, memory Z, p = 0.0005, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 30000 | < 2.1$\times10^{-5}$ (0 of 30000) | 0 | 0.00 (0 / 1, p = 1$\times10^{0}$) | 10.6 |
| Tesseract, split | 300000 | 2.8$\times10^{-6}$ [1.2$\times10^{-6}$, 6.5$\times10^{-6}$] (5) | 2 | 0.83 (1 / 2, p = 1$\times10^{0}$) | 1.05 |
| Relay-BP-5 | 300000 | 3.3$\times10^{-6}$ [1.5$\times10^{-6}$, 7.3$\times10^{-6}$] (6) | 5 | 1 | 1.23 |
| beam64 | 300000 | 3.3$\times10^{-6}$ [1.5$\times10^{-6}$, 7.3$\times10^{-6}$] (6) | 3 | 1.00 (2 / 2, p = 1$\times10^{0}$) | 1.43 |
| BP-OSD-CS10 | 300000 | 4.4$\times10^{-6}$ [2.3$\times10^{-6}$, 8.8$\times10^{-6}$] (8) | 5 | 1.33 (3 / 1, p = 6$\times10^{-1}$) | 0.359 |
| Relay-BP-1 | 300000 | 2.8$\times10^{-6}$ [1.2$\times10^{-6}$, 6.5$\times10^{-6}$] (5) | 5 | 0.83 (1 / 2, p = 1$\times10^{0}$) | 0.212 |
| BP-LSD-0 | 300000 | 7.8$\times10^{-6}$ [4.6$\times10^{-6}$, 1.3$\times10^{-5}$] (14) | 7 | 2.33 (9 / 1, p = 2$\times10^{-2}$) | 0.364 |

**[[72,12,6]] SD6, memory Z, p = 0.001, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 60000 | 1.1$\times10^{-5}$ [4.3$\times10^{-6}$, 2.9$\times10^{-5}$] (4) | 2 | 0.67 (2 / 4, p = 7$\times10^{-1}$) | 29.4 |
| GARI-NMS-8 | 200000 | 6.7$\times10^{-6}$ [3.4$\times10^{-6}$, 1.3$\times10^{-5}$] (8) | 4 | 0.23 (2 / 29, p = 5$\times10^{-7}$) | 10.6 |
| Tesseract, split | 200000 | 3.1$\times10^{-5}$ [2.2$\times10^{-5}$, 4.3$\times10^{-5}$] (37) | 21 | 1.06 (14 / 12, p = 8$\times10^{-1}$) | 2.24 |
| Relay-BP-5 | 200000 | 2.9$\times10^{-5}$ [2.1$\times10^{-5}$, 4.1$\times10^{-5}$] (35) | 19 | 1 | 2.33 |
| beam64 | 200000 | 3.3$\times10^{-5}$ [2.4$\times10^{-5}$, 4.5$\times10^{-5}$] (40) | 24 | 1.14 (16 / 11, p = 4$\times10^{-1}$) | 2.16 |
| BP-OSD-CS10 | 200000 | 3.9$\times10^{-5}$ [2.9$\times10^{-5}$, 5.2$\times10^{-5}$] (47) | 28 | 1.34 (19 / 7, p = 3$\times10^{-2}$) | 0.613 |
| Relay-BP-1 | 200000 | 4.0$\times10^{-5}$ [3.0$\times10^{-5}$, 5.3$\times10^{-5}$] (48) | 25 | 1.37 (17 / 4, p = 7$\times10^{-3}$) | 0.408 |
| BP-LSD-0 | 200000 | 6.3$\times10^{-5}$ [5.0$\times10^{-5}$, 7.8$\times10^{-5}$] (75) | 45 | 2.14 (48 / 8, p = 5$\times10^{-8}$) | 0.595 |

**[[72,12,6]] SD6, memory Z, p = 0.002, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 60000 | 1.1$\times10^{-4}$ [8.4$\times10^{-5}$, 1.5$\times10^{-4}$] (41) | 21 | 0.26 (8 / 124, p = 7$\times10^{-28}$) | 44.5 |
| GARI-NMS-8 | 60000 | 1.2$\times10^{-4}$ [8.6$\times10^{-5}$, 1.6$\times10^{-4}$] (42) | 22 | 0.27 (11 / 126, p = 7$\times10^{-26}$) | 18.1 |
| Tesseract, split | 100000 | 3.6$\times10^{-4}$ [3.1$\times10^{-4}$, 4.1$\times10^{-4}$] (215) | 122 | 0.85 (30 / 67, p = 2$\times10^{-4}$) | 5.29 |
| Relay-BP-5 | 100000 | 4.2$\times10^{-4}$ [3.7$\times10^{-4}$, 4.8$\times10^{-4}$] (252) | 144 | 1 | 5.76 |
| Relay-BP-5 alt | 50000 | 4.9$\times10^{-4}$ [4.2$\times10^{-4}$, 5.8$\times10^{-4}$] (147) | 71 | 1.16 (37 / 17, p = 9$\times10^{-3}$) | 3.54 |
| beam64 | 100000 | 4.8$\times10^{-4}$ [4.3$\times10^{-4}$, 5.4$\times10^{-4}$] (288) | 146 | 1.14 (98 / 62, p = 5$\times10^{-3}$) | 8.07 |
| beam8 | 100000 | 5.0$\times10^{-4}$ [4.4$\times10^{-4}$, 5.6$\times10^{-4}$] (298) | 156 | 1.18 (110 / 64, p = 6$\times10^{-4}$) | 1.2 |
| BP-OSD-CS10 | 100000 | 5.3$\times10^{-4}$ [4.8$\times10^{-4}$, 6.0$\times10^{-4}$] (320) | 165 | 1.27 (128 / 60, p = 8$\times10^{-7}$) | 1.29 |
| Relay-BP-1 | 100000 | 5.6$\times10^{-4}$ [5.0$\times10^{-4}$, 6.2$\times10^{-4}$] (333) | 175 | 1.32 (113 / 32, p = 8$\times10^{-12}$) | 1.17 |
| BP-LSD-0 | 100000 | 1.0$\times10^{-3}$ [9.2$\times10^{-4}$, 1.1$\times10^{-3}$] (599) | 281 | 2.38 (403 / 56, p = 8$\times10^{-66}$) | 1.02 |

**[[72,12,6]] SD6, memory Z, p = 0.003, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 10000 | 7.5$\times10^{-4}$ [5.6$\times10^{-4}$, 1.0$\times10^{-3}$] (45) | 20 | 0.32 (6 / 101, p = 2$\times10^{-23}$) | 72.5 |
| Tesseract, split | 20000 | 1.8$\times10^{-3}$ [1.6$\times10^{-3}$, 2.1$\times10^{-3}$] (219) | 108 | 0.83 (22 / 68, p = 1$\times10^{-6}$) | 15.2 |
| Relay-BP-5 | 20000 | 2.2$\times10^{-3}$ [2.0$\times10^{-3}$, 2.5$\times10^{-3}$] (265) | 141 | 1 | 18.8 |
| beam64 | 20000 | 2.6$\times10^{-3}$ [2.3$\times10^{-3}$, 2.9$\times10^{-3}$] (309) | 162 | 1.17 (105 / 61, p = 8$\times10^{-4}$) | 4.22 |
| BP-OSD-CS10 | 20000 | 3.1$\times10^{-3}$ [2.8$\times10^{-3}$, 3.4$\times10^{-3}$] (368) | 203 | 1.39 (153 / 50, p = 2$\times10^{-13}$) | 2.78 |
| Relay-BP-1 | 20000 | 2.6$\times10^{-3}$ [2.3$\times10^{-3}$, 2.9$\times10^{-3}$] (310) | 171 | 1.17 (87 / 42, p = 9$\times10^{-5}$) | 5.06 |
| BP-LSD-0 | 20000 | 5.4$\times10^{-3}$ [5.0$\times10^{-3}$, 5.9$\times10^{-3}$] (645) | 324 | 2.43 (422 / 42, p = 5$\times10^{-80}$) | 1.49 |

**[[72,12,6]] SI1000, memory Z, p = 0.0005, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 30000 | 3.9$\times10^{-5}$ [1.9$\times10^{-5}$, 8.0$\times10^{-5}$] (7) | 5 | 1.00 (1 / 1, p = 1$\times10^{0}$) | 9.75 |
| Tesseract, split | 240000 | 2.6$\times10^{-5}$ [1.9$\times10^{-5}$, 3.5$\times10^{-5}$] (37) | 17 | 1.09 (11 / 8, p = 6$\times10^{-1}$) | 1.85 |
| Relay-BP-5 | 250000 | 2.3$\times10^{-5}$ [1.6$\times10^{-5}$, 3.2$\times10^{-5}$] (34) | 18 | 1 | 1.61 |
| beam64 | 240000 | 2.9$\times10^{-5}$ [2.2$\times10^{-5}$, 3.9$\times10^{-5}$] (42) | 21 | 1.24 (11 / 3, p = 6$\times10^{-2}$) | 1.55 |
| BP-OSD-CS10 | 240000 | 2.5$\times10^{-5}$ [1.8$\times10^{-5}$, 3.5$\times10^{-5}$] (36) | 18 | 1.06 (8 / 6, p = 8$\times10^{-1}$) | 0.422 |
| Relay-BP-1 | 240000 | 2.4$\times10^{-5}$ [1.7$\times10^{-5}$, 3.3$\times10^{-5}$] (34) | 18 | 1.00 (3 / 3, p = 1$\times10^{0}$) | 0.255 |
| BP-LSD-0 | 240000 | 4.3$\times10^{-5}$ [3.4$\times10^{-5}$, 5.5$\times10^{-5}$] (62) | 25 | 1.82 (34 / 6, p = 8$\times10^{-6}$) | 0.41 |

**[[72,12,6]] SI1000, memory Z, p = 0.001, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 20000 | 1.2$\times10^{-4}$ [7.0$\times10^{-5}$, 2.0$\times10^{-4}$] (14) | 7 | 0.50 (4 / 18, p = 4$\times10^{-3}$) | 61.1 |
| GARI-NMS-8 | 60000 | 1.3$\times10^{-4}$ [9.8$\times10^{-5}$, 1.7$\times10^{-4}$] (47) | 22 | 0.55 (14 / 52, p = 3$\times10^{-6}$) | 14.6 |
| Tesseract, split | 60000 | 2.6$\times10^{-4}$ [2.1$\times10^{-4}$, 3.1$\times10^{-4}$] (92) | 45 | 1.08 (20 / 13, p = 3$\times10^{-1}$) | 4.14 |
| Relay-BP-5 | 60000 | 2.4$\times10^{-4}$ [1.9$\times10^{-4}$, 2.9$\times10^{-4}$] (85) | 46 | 1 | 3.45 |
| beam64 | 60000 | 2.9$\times10^{-4}$ [2.4$\times10^{-4}$, 3.5$\times10^{-4}$] (104) | 57 | 1.22 (41 / 22, p = 2$\times10^{-2}$) | 2.19 |
| BP-OSD-CS10 | 60000 | 3.0$\times10^{-4}$ [2.5$\times10^{-4}$, 3.6$\times10^{-4}$] (108) | 52 | 1.27 (41 / 18, p = 4$\times10^{-3}$) | 0.879 |
| Relay-BP-1 | 60000 | 3.1$\times10^{-4}$ [2.6$\times10^{-4}$, 3.7$\times10^{-4}$] (112) | 56 | 1.32 (38 / 11, p = 1$\times10^{-4}$) | 0.597 |
| BP-LSD-0 | 60000 | 4.7$\times10^{-4}$ [4.0$\times10^{-4}$, 5.5$\times10^{-4}$] (169) | 86 | 1.99 (101 / 17, p = 1$\times10^{-15}$) | 0.696 |

**[[72,12,6]] SI1000, memory Z, p = 0.002, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 30000 | 1.2$\times10^{-3}$ [1.0$\times10^{-3}$, 1.3$\times10^{-3}$] (211) | 107 | 0.40 (42 / 365, p = 2$\times10^{-65}$) | 169 |
| GARI-NMS-8 | 30000 | 1.2$\times10^{-3}$ [1.0$\times10^{-3}$, 1.3$\times10^{-3}$] (209) | 108 | 0.39 (55 / 380, p = 8$\times10^{-61}$) | 28 |
| Tesseract, split | 50000 | 2.8$\times10^{-3}$ [2.6$\times10^{-3}$, 3.0$\times10^{-3}$] (832) | 428 | 0.90 (111 / 205, p = 1$\times10^{-7}$) | 17 |
| Relay-BP-5 | 50000 | 3.1$\times10^{-3}$ [2.9$\times10^{-3}$, 3.3$\times10^{-3}$] (926) | 467 | 1 | 19.9 |
| Relay-BP-5 alt | 30000 | 3.5$\times10^{-3}$ [3.2$\times10^{-3}$, 3.8$\times10^{-3}$] (625) | 326 | 1.17 (178 / 87, p = 2$\times10^{-8}$) | 5.83 |
| beam64 | 50000 | 3.7$\times10^{-3}$ [3.5$\times10^{-3}$, 3.9$\times10^{-3}$] (1091) | 566 | 1.18 (356 / 191, p = 2$\times10^{-12}$) | 6.49 |
| BP-OSD-CS10 | 50000 | 4.2$\times10^{-3}$ [4.0$\times10^{-3}$, 4.4$\times10^{-3}$] (1247) | 639 | 1.35 (489 / 168, p = 3$\times10^{-37}$) | 3.33 |
| Relay-BP-1 | 50000 | 3.9$\times10^{-3}$ [3.6$\times10^{-3}$, 4.1$\times10^{-3}$] (1145) | 563 | 1.24 (344 / 125, p = 1$\times10^{-24}$) | 5.26 |
| BP-LSD-0 | 50000 | 7.0$\times10^{-3}$ [6.7$\times10^{-3}$, 7.3$\times10^{-3}$] (2064) | 1043 | 2.23 (1301 / 163, p = 2$\times10^{-220}$) | 1.55 |

**[[72,12,6]] SD6, memory X, p = 0.002, 6 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 20000 | 1.2$\times10^{-4}$ [7.0$\times10^{-5}$, 2.0$\times10^{-4}$] (14) | 3 | 0.36 (9 / 34, p = 2$\times10^{-4}$) | 14.7 |
| Tesseract, split | 20000 | 3.3$\times10^{-4}$ [2.4$\times10^{-4}$, 4.4$\times10^{-4}$] (39) | 22 | 1.00 (9 / 9, p = 1$\times10^{0}$) | 5.27 |
| Relay-BP-5 | 20000 | 3.3$\times10^{-4}$ [2.4$\times10^{-4}$, 4.4$\times10^{-4}$] (39) | 28 | 1 | 5.62 |
| BP-OSD-CS10 | 20000 | 4.9$\times10^{-4}$ [3.8$\times10^{-4}$, 6.3$\times10^{-4}$] (59) | 33 | 1.51 (26 / 6, p = 5$\times10^{-4}$) | 1.3 |

**[[144,12,12]] SD6, memory Z, p = 0.0005, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | n/a (0 / 0) | 45.5 |
| Tesseract, split | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 5.93 |
| Relay-BP-5 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | 1 | 10.3 |
| beam64 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 32.7 |
| BP-OSD-CS10 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 6.66 |
| Relay-BP-1 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 1.9 |
| BP-LSD-0 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 4.28 |

**[[144,12,12]] SD6, memory Z, p = 0.001, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | n/a (0 / 0) | 86.1 |
| Tesseract, split | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 13 |
| Relay-BP-5 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | 1 | 15 |
| beam64 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 34.1 |
| BP-OSD-CS10 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 7.55 |
| Relay-BP-1 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 2.75 |
| BP-LSD-0 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 6.56 |

**[[144,12,12]] SD6, memory Z, p = 0.002, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | n/a (0 / 0) | 416 |
| GARI-NMS-8 | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | n/a (0 / 0) | 140 |
| Tesseract, split | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 35.2 |
| Relay-BP-5 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | 1 | 25.3 |
| beam64 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 39.6 |
| BP-OSD-CS10 | 10000 | 3.3$\times10^{-5}$ [1.3$\times10^{-5}$, 8.6$\times10^{-5}$] (4) | 1 | n/a (4 / 0) | 18.1 |
| Relay-BP-1 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 4.98 |
| BP-LSD-0 | 10000 | 5.8$\times10^{-5}$ [2.8$\times10^{-5}$, 1.2$\times10^{-4}$] (7) | 3 | n/a (7 / 0) | 8.34 |

**[[144,12,12]] SD6, memory Z, p = 0.004, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 8000 | 9.4$\times10^{-5}$ [4.9$\times10^{-5}$, 1.8$\times10^{-4}$] (9) | 3 | 0.16 (6 / 52, p = 3$\times10^{-10}$) | 419 |
| Tesseract, split | 4000 | 4.4$\times10^{-4}$ [2.9$\times10^{-4}$, 6.7$\times10^{-4}$] (21) | 7 | 0.58 (5 / 20, p = 4$\times10^{-3}$) | 395 |
| Relay-BP-5 | 8000 | 5.7$\times10^{-4}$ [4.4$\times10^{-4}$, 7.5$\times10^{-4}$] (55) | 23 | 1 | 232 |
| beam64 | 8000 | 6.1$\times10^{-4}$ [4.7$\times10^{-4}$, 7.8$\times10^{-4}$] (58) | 25 | 1.05 (24 / 21, p = 8$\times10^{-1}$) | 331 |
| BP-OSD-CS10 | 2000 | 2.8$\times10^{-3}$ [2.2$\times10^{-3}$, 3.5$\times10^{-3}$] (66) | 29 | 3.30 (48 / 2, p = 2$\times10^{-12}$) | 163 |
| Relay-BP-1 | 8000 | 7.2$\times10^{-4}$ [5.7$\times10^{-4}$, 9.1$\times10^{-4}$] (69) | 31 | 1.25 (31 / 17, p = 6$\times10^{-2}$) | 65.8 |
| BP-LSD-0 | 8000 | 6.4$\times10^{-3}$ [5.9$\times10^{-3}$, 6.9$\times10^{-3}$] (591) | 257 | 10.75 (545 / 9, p = 4$\times10^{-148}$) | 27.2 |

**[[144,12,12]] SI1000, memory Z, p = 0.0005, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | n/a (0 / 0) | 62.3 |
| Tesseract, split | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 10.4 |
| Relay-BP-5 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | 1 | 12 |
| beam64 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 30.5 |
| BP-OSD-CS10 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 4.31 |
| Relay-BP-1 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 1.95 |
| BP-LSD-0 | 6000 | < 5.3$\times10^{-5}$ (0 of 6000) | 0 | n/a (0 / 0) | 4.21 |

**[[144,12,12]] SI1000, memory Z, p = 0.001, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS-8 | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | n/a (0 / 0) | 101 |
| Tesseract, split | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 25 |
| Relay-BP-5 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | 1 | 19.2 |
| beam64 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 36.1 |
| BP-OSD-CS10 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 13.3 |
| Relay-BP-1 | 10000 | < 3.2$\times10^{-5}$ (0 of 10000) | 0 | n/a (0 / 0) | 3.45 |
| BP-LSD-0 | 10000 | 1.7$\times10^{-5}$ [4.6$\times10^{-6}$, 6.1$\times10^{-5}$] (2) | 0 | n/a (2 / 0) | 6.88 |

**[[144,12,12]] SI1000, memory Z, p = 0.002, 12 rounds.**

| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |
|---|---|---|---|---|---|
| GARI-NMS | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | 0.00 (0 / 1, p = 1$\times10^{0}$) | 1.56e+03 |
| GARI-NMS-8 | 2000 | < 1.6$\times10^{-4}$ (0 of 2000) | 0 | 0.00 (0 / 1, p = 1$\times10^{0}$) | 242 |
| Tesseract, split | 6000 | 2.8$\times10^{-5}$ [7.6$\times10^{-6}$, 1.0$\times10^{-4}$] (2) | 0 | 0.67 (1 / 2, p = 1$\times10^{0}$) | 122 |
| Relay-BP-5 | 6000 | 4.2$\times10^{-5}$ [1.4$\times10^{-5}$, 1.2$\times10^{-4}$] (3) | 1 | 1 | 58.4 |
| beam64 | 6000 | 4.2$\times10^{-5}$ [1.4$\times10^{-5}$, 1.2$\times10^{-4}$] (3) | 2 | 1.00 (2 / 2, p = 1$\times10^{0}$) | 74.1 |
| BP-OSD-CS10 | 6000 | 2.2$\times10^{-4}$ [1.4$\times10^{-4}$, 3.6$\times10^{-4}$] (16) | 5 | 5.33 (15 / 2, p = 2$\times10^{-3}$) | 93.7 |
| Relay-BP-1 | 6000 | 5.6$\times10^{-5}$ [2.2$\times10^{-5}$, 1.4$\times10^{-4}$] (4) | 1 | 1.33 (2 / 1, p = 1$\times10^{0}$) | 12.5 |
| BP-LSD-0 | 6000 | 8.9$\times10^{-4}$ [7.0$\times10^{-4}$, 1.1$\times10^{-3}$] (64) | 17 | 21.33 (63 / 2, p = 1$\times10^{-16}$) | 16.1 |

We also ran an X-basis memory at $[[72,12,6]]$ SD6 $p=2\times10^{-3}$ on 20,000 shots, with GARI-NMS-8 run with the detector roles swapped. The X-basis rates match the Z-basis ones within noise, and GARI-NMS-8 keeps its advantage (14 against 39 block failures for Relay-BP-5, ratio 0.36, $p_{\rm binom}=2\times10^{-4}$). Because the two sectors fail at about the same rate, the logical-0 failure of the magic-state qubit, which counts $\bar X_0$ and $\bar Z_0$, is about twice the Z-basis logical-0 column above. 

| Decoder | X basis: block per round (failures, shots) | Z basis: block per round | X basis: logical-0 per shot | Z basis: logical-0 per shot |
|---|---|---|---|---|
| GARI-NMS-8 | 1.2$\times10^{-4}$ (14, 20000) | 1.2$\times10^{-4}$ | 1.5$\times10^{-4}$ | 3.7$\times10^{-4}$ |
| Tesseract, split | 3.3$\times10^{-4}$ (39, 20000) | 3.6$\times10^{-4}$ | 1.1$\times10^{-3}$ | 1.2$\times10^{-3}$ |
| Relay-BP-5 | 3.3$\times10^{-4}$ (39, 20000) | 4.2$\times10^{-4}$ | 1.4$\times10^{-3}$ | 1.4$\times10^{-3}$ |
| BP-OSD-CS10 | 4.9$\times10^{-4}$ (59, 20000) | 5.3$\times10^{-4}$ | 1.6$\times10^{-3}$ | 1.6$\times10^{-3}$ |


## Near-optimal references

In the split form, on the memory-basis DEM, Tesseract is fast enough to decode every shot of $[[72,12,6]]$, and it appears in the tables above. To see how far each decoder sits from the best achievable answer, we also ran two joint references, Tesseract on the full DEM and Relay-BP-5 on the full DEM (XYZ Relay-BP), plus the exact most-likely-error ILP on the memory-basis DEM. These are too slow for the whole file, so they decode a case-control set at $[[72,12,6]]$ SD6 $p=2\times10^{-3}$. The set $S$ holds every shot that any of the eight production decoders failed on 60,000 shared shots (the union $U$, 480 shots), plus a uniform random sample $R$ of 2,000 shots. The joint references decoded all of $U$ and 300 shots of $R$. A reference's total failure count is its failures in $U$ plus $(N-|U|)$ times its failure fraction on the sampled shots outside $U$. No reference failed on any of the 300 sampled shots outside $U$, so the totals below are the counts inside $U$.

| Decoder or reference | Block failures on the 60,000 shared shots | Logical-0 failures | Mean CPU per shot |
|---|---|---|---|
| Tesseract on the full DEM (joint reference) | 14 | 5 | about 0.9 s on random shots, 4.8 s on these |
| Relay-BP-5 on the full DEM (XYZ Relay-BP) | 29 | 12 | about 0.34 s on random shots, 1.0 s on these |
| GARI-NMS | 41 | 21 | 44.5 ms |
| GARI-NMS-8 | 42 | 22 | 18.1 ms |
| Tesseract, split | 131 | 69 | 5.29 ms |
| Relay-BP-5 | 157 | 82 | 5.76 ms |
| beam64 | 173 | 82 | 8.07 ms |
| beam8 | 183 | 90 | 1.2 ms |
| BP-OSD-CS10 | 193 | 92 | 1.29 ms |
| Relay-BP-1 | 203 | 105 | 1.17 ms |
| BP-LSD-0 | 359 | 165 | 1.02 ms |

Overlap on the 480 union shots, as (failures the joint reference fixes) / (failures both make) / (failures only the reference makes):

| Decoder | Tesseract, full DEM | XYZ Relay-BP | ILP on 80 union shots |
|---|---|---|---|
| GARI-NMS | 31 / 10 / 4 | 23 / 18 / 11 | 3 / 2 / 18 |
| GARI-NMS-8 | 26 / 13 / 1 | 21 / 18 / 11 | 1 / 5 / 15 |
| Tesseract, split | 120 / 11 / 3 | 114 / 17 / 12 | 2 / 16 / 4 |
| Relay-BP-5 | 145 / 12 / 2 | 138 / 19 / 10 | 5 / 16 / 4 |
| beam64 | 162 / 11 / 3 | 155 / 18 / 11 | 13 / 14 / 6 |
| BP-OSD-CS10 | 183 / 10 / 4 | 175 / 18 / 11 | 15 / 16 / 4 |
| Relay-BP-1 | 192 / 11 / 3 | 183 / 20 / 9 | 19 / 14 / 6 |
| BP-LSD-0 | 349 / 10 / 4 | 338 / 21 / 8 | 43 / 16 / 4 |

GARI-NMS-8 was not one of the eight decoders that define $U$, so its overlap row covers the 39 of its 42 failures that fall in $U$. The ILP column covers only the first 80 shots of $U$, where the ILP itself fails on 20.

Three things follow.

- On the split problem, Relay-BP-5 is already at the exact most likely error. Of 80 failure shots the ILP decoded, the ILP and Relay-BP-5 fail together on 16, the ILP alone fixes 5 and fails alone on 4. Tesseract on the memory-basis DEM removes only 15 to 17% of Relay-BP-5's failures (131 against 157 block failures on these 60,000 shots, 215 against 252 on the full 100,000). Swapping in the lighter logical class found by the forced decoders changes no Tesseract prediction and fixes only 5 of 82 Relay-BP-5 logical-0 failures. Better split decoders cannot beat Relay-BP-5 by much here.
- Joint decoding is where the remaining errors go. The other basis' detectors tell the decoder which X and Z faults came from the same Y or two-qubit Pauli. Joint Tesseract fails on 14 shots where Relay-BP-5 fails on 157, an 11-fold reduction, and XYZ Relay-BP fails on 29.
- GARI-NMS takes most of that gain at a fraction of the cost. It fails on 41 shots, 2.9 times joint Tesseract and 1.4 times XYZ Relay-BP, at 45 ms per shot (18 ms with 8 members) against about 0.9 s for joint Tesseract and 0.34 s for XYZ Relay-BP on random shots.

## Soft output and post-selection

We tested two kinds of confidence. Free scores come with every decode: the weight of the decoder's own solution, its iteration count, and whether it converged (non-converged shots are rejected first). The forced logical gap needs extra decodes. We append the observable-0 row of the DEM to $H$ as an extra check and decode each shot twice, once with the logical-0 class forced to 0 and once to 1. With $W^*(t)$ the lightest valid solution found in class $t$, a decoder that predicts class $c$ with its own solution weight $W$ gets the score

$$\Delta = W^*(1-c) - \min\left(W^*(c), W\right),$$

and a shot is kept when $\Delta$ is large. We computed $W^*$ with two forced decoders, Tesseract on a copy of the DEM with one extra detector for observable 0 (about 0.4 s per forced decode on $[[72,12,6]]$ at $p=2\times10^{-3}$) and BP-OSD-CS10 on $H$ with the row $L_0$ appended (about 0.03 s), and took the lighter. Relay-BP-5 on the same augmented matrix converged on only two thirds of the forced problems in a pilot, because the observable row is dense, so we dropped it.

Free scores were evaluated on every shot. The forced gap was evaluated on the case-control set described above (every failure of any decoder plus 2,000 random shots at SD6, 1,500 at SI1000), weighting each sampled non-failure by $(N-F)/(n_R-F_R)$ so the kept fraction refers to all $N$ shots. The tables give logical-0 failures among the kept shots at fixed rejected fractions, and the realised rejected fraction in parentheses for the gap rows. Gap rows count failures on the blocks of the case-control set (60,000 shots at SD6, 30,000 at SI1000). Free-score rows count failures on every shot the decoder decoded (100,000 at SD6 except 60,000 for GARI-NMS, 50,000 at SI1000 except 30,000 for GARI-NMS), so compare rows of the same kind, or compare each row with its own first column. "Forced gap" takes the lighter of the two forced decoders, "forced gap osd" uses BP-OSD-CS10 alone, and "gap cascade10" computes the Tesseract gap only on the 10% of shots with the smallest BP-OSD gap. For Tesseract the "iters" score is the number of mechanisms in its solution.

**Logical-0 failures kept, [[72,12,6]] SD6 p = 0.002.**

| Decoder and score | 0 | 0.1% | 1% | 10% | 30% |
|---|---|---|---|---|---|
| GARI-NMS-8, forced gap | 22 (0%) | 19 (0.055%) | 6 (0.98%) | 2 (10%) | 2 (30%) |
| GARI-NMS-8, forced gap osd | 22 (0%) | 20 (0.053%) | 11 (0.97%) | 7 (10%) | 3 (30%) |
| GARI-NMS-8, gap cascade10 | 22 (0%) | 19 (0.055%) | 7 (0.98%) | 7 (10%) | 3 (30%) |
| GARI-NMS-8, iters (free) | 22 | 20 | 17 | 13 | 6 |
| GARI-NMS, forced gap | 21 (0%) | 19 (0.053%) | 4 (0.98%) | 0 (10%) | 0 (30%) |
| GARI-NMS, forced gap osd | 21 (0%) | 20 (0.052%) | 8 (0.97%) | 4 (10%) | 0 (30%) |
| GARI-NMS, gap cascade10 | 21 (0%) | 19 (0.053%) | 4 (0.98%) | 4 (10%) | 0 (30%) |
| GARI-NMS, iters (free) | 21 | 20 | 17 | 8 | 4 |
| Tesseract, split, forced gap | 69 (0%) | 61 (0.063%) | 3 (0.96%) | 0 (10%) | 0 (30%) |
| Tesseract, split, forced gap osd | 69 (0%) | 62 (0.062%) | 22 (0.98%) | 10 (10%) | 3 (30%) |
| Tesseract, split, gap cascade10 | 69 (0%) | 61 (0.063%) | 10 (1%) | 10 (10%) | 3 (30%) |
| Tesseract, split, iters (free) | 122 | 119 | 103 | 58 | 26 |
| Relay-BP-5, forced gap | 82 (0%) | 71 (0.068%) | 4 (0.98%) | 1 (10%) | 1 (30%) |
| Relay-BP-5, forced gap osd | 82 (0%) | 76 (0.06%) | 26 (0.99%) | 13 (10%) | 4 (30%) |
| Relay-BP-5, gap cascade10 | 82 (0%) | 72 (0.067%) | 14 (0.96%) | 13 (10%) | 4 (30%) |
| Relay-BP-5, iters (free) | 144 | 128 | 94 | 40 | 6 |
| Relay-BP-5, weight (free) | 144 | 142 | 122 | 66 | 27 |
| BP-OSD-CS10, forced gap | 92 (0%) | 51 (0.068%) | 3 (1%) | 0 (10%) | 0 (30%) |
| BP-OSD-CS10, forced gap osd | 92 (0%) | 63 (0.098%) | 27 (0.96%) | 8 (10%) | 3 (30%) |
| BP-OSD-CS10, gap cascade10 | 92 (0%) | 51 (0.068%) | 8 (0.99%) | 8 (10%) | 3 (30%) |
| BP-OSD-CS10, iters (free) | 165 | 157 | 97 | 40 | 7 |
| BP-OSD-CS10, weight (free) | 165 | 155 | 133 | 74 | 26 |

**Logical-0 failures kept, [[72,12,6]] SI1000 p = 0.002.**

| Decoder and score | 0 | 0.1% | 1% | 10% | 30% |
|---|---|---|---|---|---|
| GARI-NMS-8, forced gap | 108 (0%) | 101 (0.09%) | 68 (0.93%) | 2 (10%) | 0 (30%) |
| GARI-NMS-8, forced gap osd | 108 (0%) | 103 (0.083%) | 95 (0.98%) | 19 (10%) | 13 (30%) |
| GARI-NMS-8, gap cascade10 | 108 (0%) | 102 (0.087%) | 69 (1%) | 19 (10%) | 13 (30%) |
| GARI-NMS-8, iters (free) | 108 | 106 | 94 | 47 | 26 |
| GARI-NMS, forced gap | 107 (0%) | 100 (0.09%) | 68 (1%) | 2 (10%) | 0 (30%) |
| GARI-NMS, forced gap osd | 107 (0%) | 100 (0.09%) | 92 (0.98%) | 23 (10%) | 15 (30%) |
| GARI-NMS, gap cascade10 | 107 (0%) | 100 (0.09%) | 69 (0.99%) | 23 (10%) | 15 (30%) |
| GARI-NMS, iters (free) | 107 | 102 | 92 | 58 | 32 |
| Tesseract, split, forced gap | 256 (0%) | 245 (0.037%) | 145 (0.97%) | 3 (10%) | 0 (30%) |
| Tesseract, split, forced gap osd | 256 (0%) | 247 (0.097%) | 171 (0.95%) | 56 (10%) | 34 (30%) |
| Tesseract, split, gap cascade10 | 256 (0%) | 245 (0.037%) | 130 (0.95%) | 56 (10%) | 34 (30%) |
| Tesseract, split, iters (free) | 428 | 421 | 387 | 248 | 107 |
| Relay-BP-5, forced gap | 276 (0%) | 255 (0.07%) | 157 (1%) | 15 (10%) | 12 (30%) |
| Relay-BP-5, forced gap osd | 276 (0%) | 267 (0.097%) | 180 (0.99%) | 66 (10%) | 40 (30%) |
| Relay-BP-5, gap cascade10 | 276 (0%) | 258 (0.06%) | 157 (1%) | 66 (10%) | 40 (30%) |
| Relay-BP-5, iters (free) | 467 | 451 | 376 | 177 | 55 |
| Relay-BP-5, weight (free) | 467 | 456 | 419 | 269 | 115 |
| BP-OSD-CS10, forced gap | 376 (0%) | 346 (0.1%) | 212 (0.95%) | 4 (10%) | 0 (30%) |
| BP-OSD-CS10, forced gap osd | 376 (0%) | 351 (0.083%) | 256 (1%) | 68 (9.9%) | 31 (30%) |
| BP-OSD-CS10, gap cascade10 | 376 (0%) | 346 (0.1%) | 230 (0.95%) | 68 (9.9%) | 31 (30%) |
| BP-OSD-CS10, iters (free) | 639 | 631 | 565 | 207 | 59 |
| BP-OSD-CS10, weight (free) | 639 | 622 | 542 | 314 | 133 |

What the numbers say:

- The forced gap computed with Tesseract is by far the best score. At $[[72,12,6]]$ SD6 $p=2\times10^{-3}$, rejecting 1% of shots leaves 3 to 6 logical-0 failures out of 60,000 for every base decoder except BP-LSD-0 (9), against 82 for Relay-BP-5 and 21 for GARI-NMS with no rejection. That is a 20-fold suppression for Relay-BP-5 and a 5-fold one for GARI-NMS at 1% rejection, and at 10% rejection no GARI-NMS failure remains.
- The base decoder still matters when we reject little or when failures are common. At 0.1% rejection GARI-NMS keeps 19 failures and Relay-BP-5 71. At SI1000 $p=2\times10^{-3}$, where the logical-0 rate is six times higher, 1% rejection leaves 68 failures for GARI-NMS and 157 for Relay-BP-5 out of 30,000, and 10% rejection leaves 2 and 15.
- The gap is only as good as the forced decoder. With BP-OSD-CS10 as the forced decoder, Relay-BP-5 keeps 26 failures at 1% rejection instead of 4. A cascade that computes the cheap BP-OSD gap first and the Tesseract gap only on the 10% least confident shots keeps 14, because the BP-OSD gap overestimates the other class's weight on some failures and calls them confident.
- Free scores are weak. Relay-BP-5's iteration count keeps 94 of 144 logical-0 failures at 1% rejection and 40 at 10%. GARI-NMS's iteration count keeps 18 of 21 at 1%. The solution weight is weaker than the iteration count for every decoder.
- The forced gap costs more than the decoders it scores. Two Tesseract forced decodes take about 0.8 s per shot on $[[72,12,6]]$ at $p=2\times10^{-3}$ and about 1 s at SI1000, against 18 to 45 ms for GARI-NMS, so $10^6$ shots of $[[72,12,6]]$ would need about 220 core-hours for the gap alone. On gross the first shot of a pilot took 20 s, so we stopped the gross gap run. In production we would compute it only on a pre-selected subset, and we have not found a cheap pre-selection that keeps all the failures.

![Post-selected logical-0 failure against rejected fraction](fig_soft.png)

## Decoding time

Mean single-thread CPU milliseconds per shot over all shots, then the 99th percentile over shots that reached the decoder, from the same runs as the tables above.

| Point | GARI-NMS | GARI-NMS-8 | Tesseract, split | Relay-BP-5 | Relay-BP-5 alt | beam64 | beam8 | BP-OSD-CS10 | Relay-BP-1 | BP-LSD-0 |
|---|---|---|---|---|---|---|---|---|---|---|
| [[72,12,6]] SD6 0.0005 |  | 10.6 / 26.6 | 1.05 / 4.11 | 1.23 / 6.85 |  | 1.43 / 3.7 |  | 0.359 / 1.85 | 0.212 / 1.25 | 0.364 / 1.88 |
| [[72,12,6]] SD6 0.001 | 29.4 / 78.1 | 10.6 / 28.8 | 2.24 / 7.08 | 2.33 / 9.99 |  | 2.16 / 4.8 |  | 0.613 / 2.8 | 0.408 / 1.74 | 0.595 / 2.73 |
| [[72,12,6]] SD6 0.002 | 44.5 / 126 | 18.1 / 51.5 | 5.29 / 25.2 | 5.76 / 27 | 3.54 / 13.3 | 8.07 / 13.7 | 1.2 / 5.57 | 1.29 / 8.77 | 1.17 / 2.96 | 1.02 / 4.03 |
| [[72,12,6]] SD6 0.003 | 72.5 / 300 |  | 15.2 / 131 | 18.8 / 253 |  | 4.22 / 23.4 |  | 2.78 / 41.5 | 5.06 / 21 | 1.49 / 7.3 |
| [[72,12,6]] SI1000 0.0005 |  | 9.75 / 24.8 | 1.85 / 5.7 | 1.61 / 8.23 |  | 1.55 / 3.81 |  | 0.422 / 2.11 | 0.255 / 1.31 | 0.41 / 2.13 |
| [[72,12,6]] SI1000 0.001 | 61.1 / 154 | 14.6 / 39.3 | 4.14 / 12.8 | 3.45 / 15.8 |  | 2.19 / 5.85 |  | 0.879 / 5.16 | 0.597 / 2.09 | 0.696 / 2.98 |
| [[72,12,6]] SI1000 0.002 | 169 / 853 | 28 / 145 | 17 / 152 | 19.9 / 277 | 5.83 / 35.6 | 6.49 / 27.3 |  | 3.33 / 45.4 | 5.26 / 33.2 | 1.55 / 8.18 |
| [[144,12,12]] SD6 0.0005 |  | 45.5 / 99.5 | 5.93 / 14 | 10.3 / 26.8 |  | 32.7 / 64.9 |  | 6.66 / 35.4 | 1.9 / 6.74 | 4.28 / 15.6 |
| [[144,12,12]] SD6 0.001 |  | 86.1 / 169 | 13 / 27.7 | 15 / 39 |  | 34.1 / 58.3 |  | 7.55 / 29.4 | 2.75 / 8.67 | 6.56 / 22.6 |
| [[144,12,12]] SD6 0.002 | 416 / 1.08e+03 | 140 / 355 | 35.2 / 131 | 25.3 / 90 |  | 39.6 / 79.3 |  | 18.1 / 536 | 4.98 / 19.2 | 8.34 / 21.5 |
| [[144,12,12]] SD6 0.004 |  | 419 / 4.72e+03 | 395 / 4.28e+03 | 232 / 6.64e+03 |  | 331 / 7.03e+03 |  | 163 / 761 | 65.8 / 988 | 27.2 / 184 |
| [[144,12,12]] SI1000 0.0005 |  | 62.3 / 126 | 10.4 / 21.9 | 12 / 33.5 |  | 30.5 / 46.5 |  | 4.31 / 18.6 | 1.95 / 7.28 | 4.21 / 15.7 |
| [[144,12,12]] SI1000 0.001 |  | 101 / 218 | 25 / 60.1 | 19.2 / 56.8 |  | 36.1 / 71.9 |  | 13.3 / 65.1 | 3.45 / 11.8 | 6.88 / 20.5 |
| [[144,12,12]] SI1000 0.002 | 1.56e+03 / 9.66e+03 | 242 / 1.84e+03 | 122 / 1.18e+03 | 58.4 / 486 |  | 74.1 / 335 |  | 93.7 / 997 | 12.5 / 134 | 16.1 / 55.2 |

How to read the cost for our use:

- A split decoder decodes one sector per call. A shot that tracks both $\bar X_0$ and $\bar Z_0$ needs two calls, so its cost per magic-state shot is twice the number above. GARI-NMS solves the joint problem in one call and its solution already contains both sectors. The C core reads out only the Z-memory observables today, so reading the X observables from the same solution needs a small change that we have not made or timed.
- At $[[72,12,6]]$ SD6 $p=2\times10^{-3}$, GARI-NMS-8 costs about 18 ms per shot and Relay-BP-5 about 6 ms per sector, so per two-sector shot GARI-NMS-8 would cost about 1.6 times Relay-BP-5 while failing 3.7 times less often.
- At this cost, $10^6$ shots of $[[72,12,6]]$ take about 3 to 8 core-hours with GARI-NMS-8, which fits a few cores. On gross the same shot count costs about 40 core-hours at SD6 $p=2\times10^{-3}$, 70 at SI1000 $2\times10^{-3}$ and 115 at SD6 $4\times10^{-3}$, which fits a few cores over a few days. Relay-BP-5 is 4 to 6 times cheaper than GARI-NMS-8 on gross at $p=2\times10^{-3}$ and 1.8 times cheaper at $4\times10^{-3}$.
- The 24 and 48 member ensembles cost 2.5 to 6.5 times more than 8 members and gave the same failure counts within noise at every point where we ran both. At gross SI1000 the 48-member ensemble averaged 1.6 s per shot, and we do not recommend it.
- BP-OSD-CS10 is cheap on $[[72,12,6]]$, but on gross at SI1000 $p=2\times10^{-3}$ it is slower than Relay-BP-5 (94 against 58 ms) and has 5 times its failures.
- An escalation hybrid pays at low $p$ and on gross. With Relay-BP-5 on every shot and GARI-NMS-8 on the 10% of shots with the most Relay-BP-5 iterations, $[[72,12,6]]$ SD6 $p=10^{-3}$ has 10 block failures (GARI-NMS-8 alone 8, Relay-BP-5 alone 35) at 4.0 ms per shot instead of 10.6 ms, and gross SD6 $p=4\times10^{-3}$ has 9 failures (the same as GARI-NMS-8) at 363 ms instead of 419 ms. At $[[72,12,6]]$ SD6 $p=2\times10^{-3}$ the hybrid needs 30% escalation to match GARI-NMS-8 (44 against 42) and saves only 25% of the cost, and at SI1000 $2\times10^{-3}$ it is both worse and slower than GARI-NMS-8 alone (hybrid.csv).

![CPU time per shot](fig_time.png)

## What we ran

### Circuits, noise and failure events

Circuits come from the existing baseline in studies/BB/baseline. bbcircuit.py builds the Bravyi depth-7 CNOT cycle, noise.py compiles it through protosim's SD6 and SI1000 passes, and run_mem.Point turns it into a stim circuit and a DEM. We imported these files and did not change them. The one adjustment is that protosim's scratch files go to our own folder. All runs are memory experiments over $d$ rounds, 6 for $[[72,12,6]]$ and 12 for $[[144,12,12]]$, with a noiseless final data readout and decompose_errors=False. The noise model has these rates.

- SD6 at $p$: DEPOLARIZE2($p$) after every CNOT, DEPOLARIZE1($p$) after single-qubit gates and on every idle live qubit in every tick, and a flip with probability $p$ after every reset and before every measurement (X_ERROR for Z-basis operations, Z_ERROR for X-basis ones).
- SI1000 at $p$: each CNOT compiled to H CZ H, DEPOLARIZE2($p$) after CZ, DEPOLARIZE1($p/10$) after single-qubit gates and on idles, reset flips $2p$, measurement flips $5p$, and DEPOLARIZE1($2p$) on qubits idling during a measurement or reset.

The memory-basis DEM has 252 detectors and 2,232 mechanisms for $[[72,12,6]]$ and 936 detectors and 8,784 mechanisms for $[[144,12,12]]$. The gross numbers match the 936 by 8,784 XZ sector quoted for the gross code in 2606.20513. The full DEM, which also keeps the other basis' detectors, has 432 detectors and 16,164 mechanisms for $[[72,12,6]]$ and 1,728 detectors and 67,752 mechanisms for gross.

We score two failure events per shot. A block failure means any of the $k=12$ logical observables of the memory basis is wrong. A logical-0 failure means observable 0 is wrong, and observable 0 stands in for the qubit that will hold the magic state. A Z-basis memory sees only $\bar Z_0$. The full logical-0 failure of the magic-state qubit is close to the sum of the Z-basis and X-basis logical-0 rates, and the X-basis check below shows the two are similar. We convert a per-shot rate $P_L$ over $r$ rounds to a per-round rate $\epsilon_r = 1-(1-P_L)^{1/r}$ and give 95% Wilson intervals. Paired comparisons between two decoders use the shots that only one of them fails, with a two-sided exact binomial test on those discordant shots.

### Same shots for every decoder

For each point we sample shots once from the full circuit with stim's detector sampler. The seed of block $b$ is fixed by a hash of the point name and $b$. Blocks hold 10,000 shots for $[[72,12,6]]$ and 2,000 for gross, and we store them bit-packed in shots/. Every decoder reads the same block files, so every comparison at a point is paired shot by shot. Split decoders receive only the memory-basis detectors. GARI-NMS and the joint references receive all detectors of the same shots.

### Decoders and settings

| Name in tables | Decoder | Settings | DEM |
|---|---|---|---|
| Relay-BP-5 | relay_bp 0.2.2, RelayDecoderF32 | $\gamma_0=0.125$, first leg 80 iterations, 300 legs of 60, stop after 5 converged solutions, memory interval $[-0.19,0.26]$ for $[[72,12,6]]$ and $[-0.24,0.66]$ for gross | memory basis |
| Relay-BP-5 alt | same | interval $[-0.24,0.66]$ on $[[72,12,6]]$, a one-point tuning check | memory basis |
| Relay-BP-1 | same | stop after the first converged solution | memory basis |
| GARI-NMS | astra-decoders/gari-nms C core, our adapter | rewired XYZ graph, 400 iterations, normalisation 0.9921875, schedule 2, random seed 1, iteration-based member selection, 24 members under SD6 and 48 under SI1000 (the paper's data files) | full |
| GARI-NMS-8 | same | 8 members | full |
| Tesseract, split | tesseract-decoder, built from source | short-beam preset: beam 15, beam climbing, no revisits, pqlimit 200,000, 16 index detector orders | memory basis |
| beam64, beam8 | IonQ BeamSearchDecoder | beam64_640iters and beam8_230iters presets of 2512.07057 | memory basis |
| BP-OSD-CS10 | ldpc 2.4.1 BpOsdDecoder | minimum sum, scaling 1.0, 200 iterations, OSD-CS order 10 | memory basis |
| BP-LSD-0 | ldpc 2.4.1 BpLsdDecoder | minimum sum, scaling 1.0, 30 iterations, LSD order 0 | memory basis |
| Tesseract (full), XYZ Relay-BP | as above | joint references, run only on case-control shots | full |
| ILP MLE | HiGHS through highspy | exact most likely error on the memory-basis DEM, warm-started from BP-OSD, 60 s limit | memory basis |

Split decoders skip shots with no memory-basis detection event and predict no flip there. CPU time is the thread CPU time of the decoder call, averaged over all shots including skipped ones. Every worker ran single-threaded under nice 19 on an Intel i5-4670 (Haswell, 3.4 GHz) node shared with other jobs, so the times are honest relative numbers and somewhat pessimistic absolute ones.

### Software we installed

All new packages went into studies/BB/decoders/venv, a venv made with `python3 -m venv --without-pip --system-site-packages` (the nodes have no ensurepip) plus a .pth file that exposes the main venv's packages read-only. Nothing was installed into the main venv.

| Package | Version | Source and how we installed it | License |
|---|---|---|---|
| relay-bp | 0.2.2 | PyPI sdist relay_bp-0.2.2.tar.gz built into a cp312 wheel with the Rust 1.96.0 toolchain already in the home directory (PyPI ships only a cp314 wheel). Source github.com/trmue/relay | Apache-2.0 |
| tesseract-decoder | source at commit 838d4f6 (20 Oct 2026) | The PyPI wheel 0.1.1.dev20261021032048 (cp312, manylinux_2_39) dies with SIGILL on the nodes' Haswell CPUs, so we uninstalled it and built the Python module from github.com/quantumlib/tesseract-decoder with its CMakeLists (-march=native). The build fetched stim, HiGHS 1.14, Boost 1.83 headers, pybind11 2.11.1 and nlohmann_json through CMake FetchContent | Apache-2.0 |
| cmake | 3.31.6 | PyPI, build tool for Tesseract only | BSD-3-Clause |
| GARI-NMS | commit 6380d52 (13 Feb 2026) | github.com/astra-decoders/gari-nms. We compiled my_decoders/hbp_decoder_v2.c with gcc -O3 -fopenmp after commenting out one per-call debug printf (code/gari_hbp_nodebug.c) and wrote our own sparse Python adapter (code/gari_adapter.py), because the repo builds its own circuits and matches columns densely | Apache-2.0 |
| BeamSearchDecoder | repo head, cloned 25 Oct 2026 | github.com/ionq-publications/BeamSearchDecoder, Cython extension built in place | CC BY-NC-SA 4.0. We used it only for this internal benchmark. Berkeley Lab's licensing office should clear it before results or code built on it are published |
| Cython | 3.1.4 | PyPI, build tool for the beam search extension | Apache-2.0 |
| from the main venv, read-only | stim 1.16.0, sinter 1.15.0, ldpc 2.4.1, pymatching 2.4.0, highspy 1.15.1, numpy 2.5.4, scipy 1.18.1 | existing | various |

We did not install Frontier, ldpc-post-selection or the telescoping decoder (it needs an H100 and Gurobi).

## Limits of this benchmark

- Memory circuits, not the injection circuit. Every number here comes from Z-basis memory (plus one X-basis check), not from Choi circuits or the T-injection proxy the plan calls for. Logical-0 failure here means $\bar Z_0$ only. The injection DEM will not split into X and Z sectors, which favours the joint decoders (GARI-NMS, joint Tesseract) over the split ones.
- Low $p$ and the gross code are thin. At $p=5\times10^{-4}$ on $[[72,12,6]]$ the decoders log 5 to 40 failures each and share most of them, so they cannot be ranked there. On gross no decoder fails at $p \le 10^{-3}$ in 6,000 to 10,000 shots, so those rows are upper bounds. On gross the decision rests on the $p=4\times10^{-3}$ point and on 2,000 to 10,000 shots per decoder elsewhere. Gross failures below $p=2\times10^{-3}$ need the rare-event methods of the plan (Phase 7) or far more cores.
- Relay-BP was not tuned. We used the published memory interval for each code family and checked one alternative on $[[72,12,6]]$, where the published $[-0.19,0.26]$ beat $[-0.24,0.66]$ by 1.16 to 1.17 times. No SI1000 interval exists in the literature, and we did not tune one.
- GARI-NMS settings are the paper's, and the member count is the only thing we varied. Its CPU cost has a long tail. At gross SI1000 $p=2\times10^{-3}$ the 48-member version averaged 1.6 s per shot, with a 99th percentile of 9.7 s and a slowest shot of 60 s, and the 8-member version averaged 0.24 s with a slowest shot of 9.5 s. Members run until they converge or reach 400 iterations, and every member runs on every shot. When no member converges the C core returns the trivial correction instead of a best guess.
- CPU times come from shared, loaded nodes (load average 5 to 6 on 4 cores) running at nice 19. They are thread CPU times, so they exclude waiting, but cache contention inflates them. Ratios between decoders measured on the same node are more reliable than absolute values.
- The forced gap's forced decoders work on the memory-basis DEM. For GARI-NMS, whose prediction also uses the other basis' detectors, that gap ignores information the decoder used. A joint forced gap (Tesseract on the full DEM with the extra detector) would fix this at several seconds per shot.
- The ILP reference stopped after 80 of the 480 failure shots to free the core for the soft-output runs, so it supports the statement that Relay-BP-5 sits at the split MLE, but it gives no total failure count.
- BeamSearchDecoder is CC BY-NC-SA 4.0. We used it only for this internal comparison.

## Files

Everything lives in studies/BB/decoders.

- LITERATURE.md is the literature review and benchmark plan this run started from.
- results.csv has one row per point and decoder over every block that decoder finished: shots, block and logical-0 failures, per-round rates with 95% Wilson intervals, CPU time statistics and convergence.
- paired.csv has one row per point and decoder against Relay-BP-5 on shared blocks, with discordant counts and exact binomial p-values.
- soft_free.csv holds the free-score post-selection curves on all shots, and soft_gap.csv the forced-gap, cascade and exact-gap curves on the case-control sets with the case-control weights.
- reference_audit.csv compares every decoder with the joint references and the ILP on the case-control shots. hybrid.csv and hybrid_ref.csv hold the escalation hybrids (cheap first decoder, GARI-NMS or a joint reference on the least confident shots). swap.csv counts failures where the forced decoders found a lighter solution in the other logical-0 class.
- fig_ler.png, fig_time.png and fig_soft.png are the figures.
- out/POINT/DECODER/bNNNN.npz hold per-shot predictions, failure flags, solution weight, iterations, convergence and CPU time. shots/POINT/bNNNN.npz hold the shared bit-packed shots and their seeds. cc/ holds the case-control selections, forced decodes and reference decodes. circuits/ and dem/ hold the stim circuits and DEMs.
- code/ holds the harness. points.py builds circuits and DEMs and samples shots, decoders2.py wraps every decoder, gari_adapter.py rebuilds the GARI matrices for our DEMs, run_block.py is the work-queue worker, make_tasks.py writes the task list, casecontrol.py runs the forced gap and the references, and analyze.py, analyze_cc.py, report_tables.py, plots.py and assemble.py produce the outputs. logs/pids.txt lists every process we started and stopped.

To reproduce a point, run code/make_tasks.py --gen, start workers with code/start_workers.sh N on a node, and run analyze.py and analyze_cc.py once the tasks finish.
