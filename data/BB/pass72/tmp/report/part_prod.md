## Production

`code/prod72.sh` ran $2\times10^5$ attempts per point in two chunks of $10^5$ (seeds 210101 to 210108), decoded every
catalyst-accepted shot with joint GARI-NMS-8 and scored it with `code/score72.py`. The rules of
`root/tmp/claude-0/scratch/c25/COMMON.md` apply: yield per attempt, exact $F$ from the engine, failure $1-F>10^{-6}$,
$P$ the mean infidelity of the kept shots, cuts only between distinct score values, and the 90% limit
$2.303/N_{\rm acc}$ where a cut keeps no failure. The comparison rows come from the final boards of
`data/ORCH/catalyst-vs-cultivation-2026-10-18.md`, which include growth into an $11\times11$ code. Cultivation's volume
per output is its volume per attempt from `data/ORCH/cc/sweep/cultvol/ev.json` divided by its yield. Results, as
follows:

{{BOARD_TABLE}}

The lowest $P$ any cut reaches, as follows:

| point | rule | best $P$ | cut | yield | failures kept |
|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | a and b | $2.8\times10^{-5}$ | 20.7 dB | 0.1806 | 1 |
| SD6 $10^{-3}$ | a | $4.2\times10^{-4}$ | 20.6 dB | 0.0325 | 3 |
| SD6 $10^{-3}$ | b | $2.7\times10^{-4}$ | 20.6 dB | 0.0325 | 2 |
| SI1000 $5\times10^{-4}$ | a | $4.3\times10^{-5}$ | 6.3 dB | 0.1166 | 1 |
| SI1000 $5\times10^{-4}$ | b | 0, $P_{90}=9.9\times10^{-5}$ | 6.3 dB | 0.1166 | 0 |
| SI1000 $10^{-3}$ | a and b | 0, $P_{90}=9.2\times10^{-4}$ | 6.6 dB | 0.0125 | 0 |

Every failure kept by a cut is a shot the first stage did not flag, credited with 30 dB. Their full gaps are 0.2 dB at
SD6 $5\times10^{-4}$, 2.4 and 15.2 dB at SD6 $10^{-3}$ and, under rule a only, $-26.7$ and $-7.7$ dB. A score with the
full gap on every shot would cut all of them, but we did not compute that score and give no yield for it.

Three things follow, as follows:

1. The yield of the native pass is the catalyst's acceptance. The forced gap costs almost nothing on top of it: the
   cuts that remove every flagged failure keep 99.8% to 100% of the catalyst-accepted shots.
2. The failures GARI makes are near ties and outright wrong classes, all with full gaps of 20.6 dB or less, so the
   forced gap separates them well. The near ties are also where the narrow-beam first stage fails.
3. The volume per output is 7 to 100 times cultivation's. Three quarters of it is the Steane factories, which
   produce two verified blocks for each of the 14 catalyst rounds of an attempt.
