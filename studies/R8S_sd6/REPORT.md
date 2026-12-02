# R8S_sd6: SD6 now beats cultivation $d_1=3$ at all three targets

The SD6 gap is closed. Under SD6 at $p=10^{-3}$ we ran s8f with the catalyst restart and growth into $11\times11$. It keeps 0.450 of attempts at $P\le10^{-5}$, 0.404 at $3\times10^{-6}$ and 0.328 at $10^{-6}$. Cultivation $d_1=3$ keeps 0.396, 0.023 and 0.023. s8f is dev22q with a compressed catalyst schedule on the same 128 qudits. Failures count $1-F&gt;10^{-6}$ from the exact engine record, and every decision row comes from held-out seeds 88001-88999. The REPORT.md write was refused, so this message is the full report.

## Idle profile

Catalyst-data locations that idle at the full SD6 rate:

| design | idle | pass window | ticks |
|---|---|---|---|
| dev22q | 636 | 540 | 115 |
| s8a, cycles after columns 2, 5 and 6 of each gate | 486 | 390 | 101 |
| s8b, outer rounds start one tick earlier | 441 | 345 | 96 |
| s8d, early fan-out, shift inside a measurement tick | 423 | 327 | 94 |
| s8f, s8d without the end cycle | 390 | 327 | 89 |

In dev22q the 636 locations split into:
- waits for outer rounds 306
- CC layers 144
- pass cycles 84
- last cycles 54
- preparation 42
- shift 6

The waits had one cause. cat_every counted layers across both gates, so in gate 2 the catalyst finished a cycle and then sat through a whole outer round. s8f still has waits 117, CC layers 108, pass cycles 102, preparation 42 and last cycle 21. CC-layer idle can't shrink, since the engine needs each catalyst qutrit to see its layers in opening order. The cut is 39%, short of the half we aimed for, and both variants that reached half failed (items 3 and 5). First-order catalyst-rule rejections fell from 0.710 to 0.504 per attempt.

## Candidates

1. **s8a, s8b, s8d.** Each step raised the pass screen, with Ymax 0.350, 0.392, 0.416 and 0.423.
2. **s8f, adopted.** Zero mode, the full census (102,354 rows), the random pair test (300k) and a targeted copy-catalyst pair test (10,000 pairs) are all clean.
3. **MX strip (s8e, s8g, s8h, s8i), rejected.** Measuring copies in X after their last CC removes the copy flags and reached 0.50 at $10^{-5}$ held out. But a copy reset error plus one catalyst fault then fails confidently in about 1% of outcome draws. One held-out failure at est $3\times10^{-8}$ showed it, and forced faults confirmed it. Neither the census nor the random pair test can see that class. s8h also fails its census.
4. **Late catalyst events (idea 2), dropped.** Worth 0.0073 per attempt.
5. **Fewer outer rounds (idea 3), rejected.** s8j drops the zevery rounds (idle 300) and s8j2 keeps two mid rounds (idle 354). Yield at est $\le10^{-5}$ falls from 0.344 to 0.218 and 0.210, and counted failures roughly triple.
6. **Smaller catalyst (idea 4), not built.** No CSS qutrit code with $k=1$, $d=3$ has fewer than 7 qutrits. The 7-qutrit colour code needs flags to reach fault distance 3. We estimated 4 to 6 hours with a real risk of distance 2, and s8f met the targets first.
7. **Restart, free.** Conditional Ymax is 0.5498 against 0.5499 on s8gW2 and 0.5139 against 0.5142 on s7fW2, with equal failures.
8. **Confident failures.** s8f has one at 82.6 dB (rank $Y=0.168$) and s7f has one at 74.7 dB. Forced on the noiseless twin, each needs three catalyst faults. That is the class R7F found in dev22q and dev17l.

## SD6 scoreboard

$p=10^{-3}$, restart, $11\times11$ growth, 8.2M attempts. Columns are yield with failures in brackets, qudit-rounds per output at $10^{-6}$, and qudits for the pass and end to end.

| | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out | qudits |
|---|---|---|---|---|---|
| s8f | 0.450 (39) | 0.404 (11) | 0.328 (3) | 5.4k | 128, 241 or 266 |
| dev22q (R7D) | 0.295 | 0.229 | 0.202 | 9.2k | same |
| cultivation $d_1=3$ | 0.396 | 0.023 | 0.023 | 172k | 15, 454 |
| cultivation $d_1=5$ | 0.050 | 0.050 | 0.045 | 20.0k | 42, 463 |

- **At $Y=0.30$:** our $P$ is $2.3\times10^{-7}$ (90% upper limit $1.8\times10^{-6}$). Cultivation is at $3.0\times10^{-6}$.
- **At $Y=0.40$:** our $P$ is $2.6\times10^{-6}$, upper limit $5.3\times10^{-6}$.
- **Volume at $10^{-5}$:** 3.9k qudit-rounds per output against cultivation's 10.1k.
- **Against dev22q + R at fixed yield:** 64 failures in 950k against 6 in 2.55M at $Y=0.35$ ($p=10^{-29}$), and 12 in 814k against 1 in 2.19M at $Y=0.30$ ($p=1.5\times10^{-6}$).

## SI1000 scoreboard

s7f is dev17l + L6 with the s8f schedule, restart and $11\times11$ growth, on the same 128 qudits. 4.4M attempts.

| | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| s7f | 0.449 (19) | 0.396 (5) | 0.319 (1) | 6.8k |
| dev17l + L6 + R (R7D) | 0.442 (29) | 0.375 (7) | 0.312 (2) | 7.7k |
| cultivation $d_1=3$ | 0.411 | 0.283 | 0.043 | 88.7k |
| cultivation $d_1=5$ | 0.033 | 0.032 | 0.026 | 26.2k |

The port lifts Ymax from 0.487 to 0.514. Failures at fixed yield don't differ ($p\ge0.3$), so the small gains at the three targets are within noise. Most SI1000 catalyst noise comes from the $2p$ resonator idle in measurement ticks, and the new schedule barely changes that.

## Leftovers and files

- One laptop s7f chunk (s88547) was still running at the end and is not in the pool.
- No R8S jobs are queued and no cloud process is running. Parked jobs are in studies/R8S_sd6/jobs/held.

Files are in @QCAT_ROOT@/studies/R8S_sd6 (cloud) and @QCAT_ROOT@/studies/R8S_sd6 (laptop):
- NOTES.md (milestones 22 and 23 hold the final numbers)
- data/merge_s8f_all.json
- data/merge_s7f_all.json
- data/idle_*.json
- data/r7d_ref.json
- fail/ (failure replays and forced-fault results)
- code/build8.py