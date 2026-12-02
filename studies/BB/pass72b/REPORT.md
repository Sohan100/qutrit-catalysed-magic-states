# Native catalyst pass on the [[72,12,6]] bivariate bicycle code, second version

pass72b, Oct 27 and 28 2026. Sohan approved the plan to rebuild the native $[[72,12,6]]$ pass with the $5\times3$
catalyst (the review's fix 1), drop the outer round in the middle of each gate (fix 3), run each column's layer right
after an outer Z round on its checks, then run the census, the class checks and production at $5\times10^{-4}$ and
$10^{-3}$. Everything lives in `studies/BB/pass72b`. pass72, its review and the LADDER report are the background
(`studies/BB/pass72/REPORT.md`, `studies/BB/pass72/REVIEW.md`, `studies/LADDER/REPORT.md`). Nothing outside this folder
changed.

## Answer

The fixes buy the yield the review predicted, but the pass still reaches no $P\le10^{-5}$ cut with the score we
fixed before production, as follows:

1. Yield. The catalyst keeps 0.426 of the attempts under SD6 and 0.380 under SI1000 at $5\times10^{-4}$, and 0.183
   and 0.141 at $10^{-3}$. That is 2.4 and 3.3 times pass72 at $5\times10^{-4}$ and 5.5 and 11 times at $10^{-3}$.
   The census gives $B=1{,}704$ (SD6) and 1,911 (SI1000), half of pass72's, and $e^{-Bp}$ matches every measured
   yield to within 0.007. The review predicted $B$ of 1,600 to 1,750 and SD6 yields of 0.43 and 0.18.
2. Infidelity at the loosest cut. Joint GARI-NMS-8 gets 125, 402, 65 and 191 accepted shots wrong, so
   $P=1.4\times10^{-3}$, $1.1\times10^{-2}$, $8.5\times10^{-4}$ and $6.6\times10^{-3}$ (SD6 then SI1000, $5\times10^{-4}$
   first), 2.3 to 2.9 times pass72's. Nearly every failure has $F=0$. We think the X checks, now measured only in the
   preparation, between the gates and in the ideal final round, catch fewer Z errors on the outer data.
3. $P\le10^{-5}$. No cut of either first-stage rule reaches it at any point. The narrow-beam first stage leaves
   failures unflagged, 5 (SD6) and 1 (SI1000) at $5\times10^{-4}$ under rule b and 27 and 19 at $10^{-3}$, and each
   keeps its credited 30 dB. The lowest $P$ is $5.9\times10^{-5}$ and $1.3\times10^{-5}$ at $5\times10^{-4}$, at
   yields of 0.423 and 0.379.
4. With the full gap on every shot, which we estimate but did not run, $5\times10^{-4}$ would reach $P\le10^{-5}$ at
   a yield of about 0.42 (SD6) and 0.38 (SI1000), against 0.72 and 0.70 for the surface design. At $10^{-3}$, 10 SD6
   failures and 3 SI1000 failures score 30 to 66 dB, and the estimate falls to about 0.14 and 0.06, against 0.44 and
   0.43.
5. Volume. An attempt costs 1,800 to 2,300 qudit-rounds, about a fifth of pass72's, since the factories are gone.
   Per output that is 4,600 (SD6) and 6,000 (SI1000) at $5\times10^{-4}$, near the surface design's 3,000 to 3,500,
   and 10,000 and 16,000 at $10^{-3}$, all at the loosest cut.
6. Fault distance. $d_{\rm eff}\le4$ on both noise models, by the bracketed set $X_1X_2X_3X_4$, which leaves no
   detection event. No single fault fails. Two- and three-fault sets do fail, as in pass72. The two-fault ones score
   at most 8 dB, the three-fault half-cancelled windows score up to 8 dB (SD6) and 30 dB (SI1000), and the
   three-fault bracketed sets score 30 to 63 dB with a coefficient near 1, about $10^{-9}$ per kept attempt at
   $10^{-3}$. The production failures above 30 dB have $F=0$ and 19 to 62 detection events, so they are not these
   sets.

So fixes 1 and 3 close most of the yield gap at $5\times10^{-4}$, and they cost outer decoding confidence. At
$10^{-3}$ the pass stays far from the surface design.

## Design

### What changed against pass72

The outer code, the logical, the depth-7 schedule, the column order $7,8,27,9,10,29$, the decoder, the score and the
$\lambda$ prior rule are pass72's. Three things changed, as follows:

1. Catalyst. The $5\times3$ qutrit surface code (`qsurf:5:3`, 15 data qutrits, $d_X^{\rm cat}=5$, $d_Z^{\rm cat}=3$,
   14 checks) replaces $[[19,1,6]]_3$, its Steane rounds, its offline factories and its TSUM blocks. Its own ancillas
   come in two sets that alternate between cycles (28 ancilla qutrits), so a cycle has four gate ticks and one
   measurement tick. It runs in detect mode with absolute cycle detectors and the surface design's acceptance rule
   tl2s (`code/accept72.py`): no post-selected detector fired, no catalyst check deviates in two slots of its series,
   zero X-check syndrome in the final readout, and raw $\lambda=1$.
2. No outer round inside the gates. pass72's round after the third layer is gone. The full round between the gates
   stays.
3. Schedule. Each column's three Z checks are measured right before its layer and again right after it (the colz
   rounds of `code/build72.py`).

`code/build72.py` is a copy of pass72's builder with these additions, and `code/mkpir.py` holds the knobs.

### Control groups

Five groups of three qutrits, $\{1,7,12\},\{4,10,14\},\{0,5,8\},\{2,9,13\},\{3,6,11\}$, the partition of the LADDER
point o7c53_g5. The largest overlap of a group with any of the 21 lightest $\hat X_L$ supports is $g_X=2$, so the
stuck-control term is $2+d_X^{\rm cat}-g_X=5$. A layer has five controls, the column qubit and four copies, a fan-out
of depth 3 and three CC ticks.

### Catalyst cadence

A full catalyst cycle runs after layers 1, 3, 4, 5 and 6 of each gate, ten in all, after one preparation cycle whose
detectors open the tl2s series of each check. The next layer's CC may start in the measurement tick of a cycle, and
the shift sits in the measurement tick of the cycle after gate 1, since the catalyst data are idle in both. Gate 2
then has $c=5$ catalyst Z readouts.

The plan asked for at least four Z readouts during gate 2, for example a cycle after every second layer and a Z-only
cycle before the final readout. That gives $c=4$ for the LADDER's N1 class, an error made before gate 2 and never
cancelled. It does not protect the half-cancelled class, which is one fault cheaper. An error $E$ on a boundary
catalyst qutrit made just before the CC of layer $s$, and $E^{-1}$ made just after the CC of layer $e$ (layers counted
1 to 12 over both gates), leaves $E$ only in the branches where the column bits of layers $s$ to $e$ have odd parity.
Every readout after layers $s,\dots,e-1$ deviates in every branch and tl2s forgives one deviation per check, so the
set costs
$$t(s,e)=2+\max\bigl(0,\ n_{\rm in}(s,e)-1\bigr)$$
faults, with $n_{\rm in}$ the readouts after layers $s$ to $e-1$. The accepted branches carry Z on the $k=e-s+1$
columns of the window. The decoder corrects $k\le2$ and ties at $k=3$. It completes $k=4$ and $k=5$ to $\bar Z$, and
any six consecutive layers hold every column once, so $k=6$ measures $\bar Z$ itself ($F=1/2$, no detection event in
the outer code). The $E^{-1}$ placed just before the last two readouts of gate 2 does the job of the masks the N1 set
needs on them, which is why this set is one fault cheaper than N1. `code/cadence_weights.py` counts the cheapest set
for each pattern, as follows:

| cycles after layers, each gate | cycles in all | $c$ | $k=4$ | $k=5$ | $k=6$, $F=1/2$ |
|---|---|---|---|---|---|
| 2, 4, 6, and a Z-only cycle before the readout | 7 | 4 | 2 | 3 | 3 |
| 1, 3, 5, 6 | 8 | 4 | 2 | 3 | 4 |
| 1, 3, 4, 5, 6 (chosen) | 10 | 5 | 3 | 4 | 5 |
| every layer | 12 | 6 | 4 | 5 | 6 |

The first pattern has a three-fault set with $F=1/2$, so its fault distance is 3, not 4. The forced window test on a
screening circuit of that pattern (`logs/dev_win_b2s3.log`) found 42 failing two-fault windows out of 1,890, at 6 dB
(three layers, ties) and 29 dB (four layers). We took the cheapest pattern whose $k=5$ and $k=6$ sets both need four
faults or more. Of the three five-cycle patterns it has the best yield, since layers 2 and 3 run one tick apart.
The forced tests on the production circuits below confirm the counts.

### Schedule around each layer

An X on a column qubit is seen only by the three outer Z checks that hold it, and no Z check holds two column qubits.
The colz rounds measure a column's three checks with the depth-7 Z-only layout of the other outer rounds, as
follows:

1. Before the layer, the round sits so that the column's last Z-check CNOT (slot 5) is in the tick just before the
   first fan-out CNOT. Its slot-6 CNOTs and its measurement overlap the fan-out.
2. After the layer, the round sits so that the column's first Z-check CNOT (slot 3) is in the first tick after the last
   unfan CNOT. Its reset and slots 1 and 2 overlap the unfan.
3. Rounds of different columns use different ancillas and run alongside the other columns' layers. A round moves
   later, or its layer does, until no qubit is used twice in a tick, its ancillas were measured before its reset, and it
   overlaps no full outer round.
4. The first layer of each gate fans out within 3 ticks of the column's last Z-check CNOT in the second preparation
   round or in the round between the gates, so it gets no round of its own (`colz_slack` 3). The round between the
   gates also serves as the round after the last layer of gate 1.
5. Under SI1000 every tick that resets or measures adds the $2p$ resonator error to every idle qudit, the catalyst
   included. The rounds therefore put their resets and measurements into ticks that already reset or measure, while
   they are placed and again once the whole pass is placed (`colz_align`, `colz_rm_align`).

The catalyst preparation is aligned to end at the first layer's CC, and the catalyst final readout no longer waits for
the SI1000 copy flags. The window from a column's last Z-check interaction to its fan-out, and from its unfan to its
next Z-check interaction, is now 0 ticks for 20 of the 24 layer ends, 1 tick for one and 2 ticks for three (the first
layer of each gate and the last layer of gate 1, `meta['colz']` of each PIR). pass72 had windows of up to 15 ticks.

### Copies

Under SD6 each layer gets four fresh copies from six pools, measured after the unfan with post-selected flags, as in
pass72. Under SI1000 pass72's twelve pools of two reused copies would be 24 qubits here, alive from tick 0 and hit by
every resonator tick. The screening put them at 1,263 of $B=2,924$. Two pools of four copies, each reset just before
its first fan-out and flagged once at the end in a tick that already measures, cost 350.

### Screening

`code/screen_all.sh` builds each variant with `code/varcmp.py`, checks it in the engine's zero mode and runs 6,000
attempts with one seed per noise point for every variant (220001 to 220004, zero mode 220005). The yield is the
catalyst-level yield per attempt, before any outer decoding: no post-selected detector, tl2s, the final syndrome and
$\lambda$. $B_{\rm eff}=-\ln Y/p$ includes the pair term. The last column counts the shots joint GARI-NMS-8 gets wrong
at the loosest cut, out of the accepted ones, a rough check of the outer decoding. All 79 lines are in
`logs/screen_table.txt` and `logs/screen_v1.jsonl` to `logs/screen_v7.jsonl`. The steps that fixed the design, at
$10^{-3}$ unless marked, as follows:

| variant | half-cancelled, $k=4,5,6$ | SD6 $Y$ | SD6 life, ticks | SD6 GARI wrong | SI1000 $Y$ | SI1000 GARI wrong |
|---|---|---|---|---|---|---|
| cycle after every layer, Z cycle at the end, two preparation cycles | 4, 5, 6 | 0.113 (0.337 at $5\times10^{-4}$) | 115 | 10 / 679 | 0.031 (0.183) | 1 / 184 |
| cycle after every second layer, Z cycle at the end | 2, 3, 3 | 0.152 (0.396) | 98 | 6 / 910 | 0.053 (0.231) | 0 / 319 |
| as the line above, doubled cycles | | 0.109 | 116 | 16 / 655 | | |
| as two lines above, no round between the gates | 2, 3, 3 | 0.223 | 79 | 38 / 1337 | | |
| every second layer, Z cycle at the end, one preparation cycle | 2, 3, 3 | 0.174 | 93 | 10 / 1045 | 0.063 | 2 / 379 |
| the same, its detectors in the tl2s series | 2, 3, 3 | 0.185 | 93 | 10 / 1108 | | |
| the same, SI1000 two copy pools reset late | 2, 3, 3 | | | | 0.130 | 4 / 782 |
| the same, round between the gates after the last layers, slack 3 | 2, 3, 3 | 0.232 | 76 | 5 / 1392 | 0.184 | 6 / 1104 |
| cycles after layers 1, 3, 5, 6 | 2, 3, 4 | 0.219 | 79 | 9 / 1314 | 0.139 | 6 / 831 |
| cycles after layers 1, 2, 4, 5, 6 | 3, 4, 5 | 0.167 | 97 | 8 / 1001 | 0.107 | 7 / 640 |
| cycles after layers 1, 2, 3, 5, 6 | 3, 4, 5 | 0.181 | 93 | 12 / 1083 | 0.108 | 6 / 650 |
| cycles after layers 1, 3, 4, 5, 6, chosen | 3, 4, 5 | 0.189 (0.429) | 91 | 9 / 1135 (4 / 2573) | 0.122 (0.343) | 5 / 734 |
| the same, SI1000 final readout not waiting for the copy flags, colz resets and measurements aligned | 3, 4, 5 | | | | 0.136 | 5 / 813 |
| cycle after every layer, one preparation cycle, no Z cycle at the end | 4, 5, 6 | 0.152 | 105 | 21 / 910 | 0.093 | 5 / 557 |

What each step showed, as follows:

1. One preparation cycle instead of two gains about 15% at $10^{-3}$. Putting its detectors into the tl2s series
   gains a little more under SD6, where the surface design kept them strict.
2. Under SI1000, pass72's way of reusing copies costs most of the yield here. Two pools reset late fix it.
3. The round between the gates is worth keeping. Without it GARI gets 38 of 1,337 accepted shots wrong instead of 6 of
   910, since the X checks are then measured only in the preparation and in the ideal final round.
4. Doubling the cycles costs far more than it buys.
5. The five-cycle pattern costs about 20% of the yield at $10^{-3}$ against a cycle after every second layer, and buys
   a fault distance of 4 for the half-cancelled class.

### What the colz rounds cost

The same knobs with and without the colz rounds, 6,000 attempts each, as follows:

| noise | $p$ | $Y$ with colz | $Y$ without | catalyst life with and without, ticks |
|---|---|---|---|---|
| SD6 | $5\times10^{-4}$ | 0.429 | 0.424 | 91 and 91 |
| SD6 | $10^{-3}$ | 0.189 | 0.190 | 91 and 91 |
| SI1000 | $5\times10^{-4}$ | 0.343, before the SI1000 tuning | 0.427 | 102 and 93 |
| SI1000 | $10^{-3}$ | 0.136 | 0.172 | 93 and 93 |

Under SD6 the rounds cost nothing we can measure once the layers, the catalyst preparation and the round between the
gates are placed around them, and the catalyst lives 91 ticks either way. Our first colz circuits lived 20 ticks
longer than this, mostly waiting between the gates, so the placement matters more than the rounds. Under SI1000 the
rounds still cost about a fifth of the yield at $10^{-3}$ with the same catalyst life. Nine ticks still reset or
measure only colz ancillas (38 against 29 such ticks in the compiled circuit), and each adds the $2p$
resonator error to every idle qudit, the 15 catalyst data qutrits and the eight copies included. The summed rate of all noise locations on the catalyst data at $10^{-3}$ rises from 1.31 to 1.42, while under SD6 it is 1.37 in both circuits.

What the rounds buy is the bracketed class. Without them the column windows run from the preparation or from the
round between the gates to the layer and from the layer to the next full round, 36 ticks in all for every column, and $A_4$ of the screening circuit with cycles after layers 1, 2,
4, 5, 6 is 54,600 ($S_1=225.7$, $S_2=241.8$), 24 times pass72's 2,294, since pass72's round inside the gates is gone
too. With them $A_4=0.034$ (SD6) and 0.081 (SI1000).

### Sizes

`code/mkpir.py` holds the knobs and builds `pir/p72b_<noise>_<p>.pir`, as follows:

| | SD6 | SI1000 |
|---|---|---|
| ticks, compiled (original) | 114 | 216 (116) |
| noise locations | 10,025 | 25,425 |
| peak qubits and qutrits | 148 and 29 | 152 and 43 |
| copies | 6 pools of 4, fresh and flagged per layer | 2 pools of 4, reused, flagged once at the end |
| catalyst life, preparation to final readout | 91 ticks | 93 ticks |
| full catalyst cycles | 1 preparation and 10 | 1 preparation and 10 |
| colz rounds | 21 (three layers use a full round instead) | 21 |
| mirror DEM detectors (X-type, Z-type) and mechanisms | 364 (144, 220), 10,947 | 324 (144, 180), 10,897 |
| volume of an attempt that runs to the end, qudit-rounds | 2,077 | 2,314 |

pass72 had 137 and 284 compiled ticks, 35,000 and 75,343 locations and about $10^4$ qudit-rounds per attempt, three
quarters of it in the factories.

## Fault distance

The LADDER floor with the review's correction gives
$$t_{\rm floor}=\min\bigl(d_X^{\rm cat},\ 2+d_X^{\rm cat}-g_X,\ c,\ d_Z^{\rm cat}+2,\ 4,\ d_{\rm out}\bigr)
=\min(5,\ 5,\ 5,\ 5,\ 4,\ 6)=4 .$$
The floor counts the sets a strict cut cannot remove. Our boards credit an unflagged shot with $G_{\rm op}=30$ dB, so a
failure that scores above 30 dB survives every cut we use. We therefore give each class its cheapest failing set we
found, that set's score at $10^{-3}$, and whether the count is a proven lower bound or only an upper bound by
construction, as follows:

| class | cheapest failing set found | score at $10^{-3}$ | status |
|---|---|---|---|
| single faults | none, three draws per fault | | lower bound, every failure needs 2 faults or more |
| bracketed flips | $X_1X_2X_3X_4$, 4 faults, $F=1/4$ | 71.4 dB (SD6), 72.4 dB (SI1000), no detection event | upper bound 4 by construction, on every column |
| bracketed, three faults | $X_1X_2X_3$ and $X_2X_3X_4$, $F=1/4$ | 55 to 63 dB and 30 to 52 dB | 3-fault failures above $G_{\rm op}$, coefficient about 1 |
| bracketed, two faults | $X_2X_3$, $X_1X_4$ | 0 to 7 dB, ties | removed by any cut above 7 dB |
| $\hat Z_L$ before gate 1 and a gate-2 bracket | 5 faults, $F=1/4$ | 71.4 dB | upper bound $d_Z^{\rm cat}+2=5$, and 3 and 4 fault versions pass or are rejected |
| half-cancelled, 6-layer window | 5 faults, $F=1/2$ | 2.5 to 54 dB | upper bound 5, and every set one mask short is rejected |
| half-cancelled, 5-layer window | 4 faults | up to 54 dB | upper bound 4, one mask short rejected |
| half-cancelled, 3- and 4-layer windows | 3 faults | up to 8 dB (SD6), 30 dB (SI1000) | two-fault windows of 4 layers or more all rejected |
| N1, error before gate 2 never cancelled | $c=5$ | | counting only |
| stuck control | 5 faults, $F=1/4$, accepted in about $10^{-3}$ of the shots | 71.4 dB | upper bound 5 under SD6, no accepted set in 20,000 shots each under SI1000 |
| catalyst $\hat X_L$ between the gates | $d_X^{\rm cat}=5$ | | code distance only |
| outer code | $d_{\rm out}=6$ | | code distance, and no detector-free logical mechanism in the mirror |
| random pairs | none above 0 dB | | sample of 20,000 pairs per noise model |

So $d_{\rm eff}\le4$ holds on both noise models, by the four-fault bracketed set. That 4 is also the floor, in the
LADDER sense, holds as far as we checked, as follows:

1. Verified as lower bounds: single faults (exhaustive, three draws), and the half-cancelled windows within the
   construction (every set one mask short is rejected, 934 per noise model, and every two-fault window of four or
   more layers is rejected).
2. Only bounded from above by construction: the bracketed class (4), the stuck control (5), the $\hat Z_L$ class (5,
   with its 3- and 4-fault versions rejected or decoded right).
3. Only bounded by code distance or counting: the catalyst $\hat X_L$ (5), N1 (5), the outer code (6).
4. Not covered: three-fault sets outside these classes. The random pairs are a sample, not an enumeration.

At the cuts we can use, the three-fault bracketed sets act as score-blind failures, as in pass72 and in the surface
design. Their coefficient is about $S$ of one gate times the rate of single X faults in the windows of the other gate,
about 1 to 2 here (`code/review/brk_coef.py`, an upper estimate), so at $10^{-3}$ they add about $10^{-9}$ per kept
attempt. In pass72 both factors were larger, $S$ alone by about 200.

## Class checks

Every check forces faults into the zero-rate twin of the $10^{-3}$ PIR (`code/force72.py`, noise lines kept at rate
0 so locations keep their indices), runs the engine, applies tl2s and $\lambda$, decodes with joint GARI-NMS-8 and
scores the shot with the full Tesseract forced gap of the production setting (`code/classes72b.py`). Outputs are in
`checks/`.

### Bracketed control flips

$X_1$ is the last noise location on the column qubit before its gate-1 layer, $X_2$ the first after it, $X_3$ and
$X_4$ the same around its gate-2 layer, as the review's `brk.py` picks them. With the colz rounds, $X_1$ is the
error of the column's last Z-check CNOT right before the fan-out and $X_2$ the error of the last unfan CNOT.
Every column, 16 shots per set, as follows:

| set | faults | SD6: accepted / wrong of 96 | score of the wrong shots | SI1000: accepted / wrong of 96 | score |
|---|---|---|---|---|---|
| $X_1X_2$, $X_3X_4$, $X_1X_3$, $X_2X_4$ | 2 | 0, $\lambda\ne1$ | | 0 | |
| $X_1X_4$, $X_2X_3$ | 2 | 96 / 48 | 0 to 5.6 dB, ties | 96 / 48 | $-1.1$ to 7.2 dB |
| $X_1X_2X_4$, $X_1X_3X_4$ | 3 | 0 | | 0 | |
| $X_1X_2X_3$ | 3 | 96 / 96, $F=1/4$ | 55.2 to 62.7 dB | 96 / 96 | 57.0 to 63.0 dB |
| $X_2X_3X_4$ | 3 | 96 / 96 | 30.0 to 42.7 dB | 96 / 96 | 37.6 to 51.5 dB |
| $X_1X_2X_3X_4$ | 4 | 96 / 96, no detection event | 71.4 dB | 96 / 96 | 72.4 dB |
| $X_1X_2$ on column $r$, $X_3X_4$ on column $r+1$ | 4 | 96 / 96 | 71.4 dB | 96 / 96 | 72.4 dB |

The four-fault set leaves no detection event, so its score is the zero-syndrome gap of the noiseless check, 71.4 and
72.4 dB. It caps the fault distance at $d_{\rm eff}\le4$ on both noise models. The two-fault sets are decoder ties, as in
pass72. The three-fault sets score 30 to 63 dB, which is above $G_{\rm op}$, so no cut of our boards removes them.

The coefficient `code/review/brk_coef.py` gives, with the windows ending at the column's Z-check interactions (an X
check does not see an X on the column, so the review's version would cut the window short next to the round between
the gates), as follows:

| circuit | $S_1$ | $S_2$ | $A_4=S_1S_2$ | $A_4p^4$ at $10^{-3}$ | rough $A_3$ of $X_1X_2X_3$ and $X_2X_3X_4$ |
|---|---|---|---|---|---|
| pass72b SD6 | 0.240 | 0.142 | 0.034 | $3.4\times10^{-14}$ | 1.0 and 0.7 |
| pass72b SI1000 | 0.384 | 0.211 | 0.081 | $8.1\times10^{-14}$ | 1.8 and 1.2 |
| same knobs without colz rounds, SD6 (screening circuit, cycle pattern 1, 2, 4, 5, 6) | 225.7 | 241.8 | 54,600 | $5.5\times10^{-8}$ | |
| pass72 SD6 (review) | 43.7 | 52.6 | 2,294 | $2.3\times10^{-9}$ | |
| final surface design SD6 (review) | 1.56 | 1.92 | 3.0 | $3.0\times10^{-12}$ | |

The rough $A_3$ multiplies $S$ of one gate by the summed rate of single X faults in the windows of the other gate,
without tracing each fault, so it is an upper estimate.


### $\hat Z_L$ of the catalyst

A lightest $\hat Z_L$ of the $5\times3$ catalyst has weight 3 (qutrits 0, 5, 10). We put it on the idle locations right
before gate 1, in both powers, alone and with column faults, on every column, 16 shots per set (`checks/zl.*`). Both
noise models give the same picture, as follows:

| set | faults | result, every column |
|---|---|---|
| $\hat Z_L$ alone | 3 | rejected by $\lambda$ |
| $\hat Z_L$ and an $X_2$ that persists | 4 | accepted, decoded right |
| $\hat Z_L$ and the gate-1 bracket $X_1X_2$ | 5 | accepted, decoded right |
| $\hat Z_L$ and the gate-2 bracket $X_3X_4$ | 5 | accepted and wrong, $F=1/4$, 71.4 dB (SD6), 72.4 dB (SI1000) |
| $\hat Z_L^2$ with any of these | 3 to 5 | rejected by $\lambda$ |

This is the review's claim 3 on the new catalyst. The cheapest failing $\hat Z_L$ set costs $d_Z^{\rm cat}+2=5$
faults. It is the bracketed class on top of a catalyst logical, so it scores the same.

### Half-cancelled catalyst errors

The forced test puts $E\in\{X,Z,XZ\}$ on every catalyst data qutrit at its last noise location before its CC of layer
$a$ and $E^{-1}$ in its CC noise of layer $b$, for every window $a\le b$ in each gate, two shots per set. The masked
version adds one readout error, in both powers, on each check that sees $E$ for all but one of the readouts inside the
window, which is the cheapest way through tl2s by the counting above. One mask fewer per check should be rejected,
which checks the count from below. Results, as follows:

| test | sets | accepted shots | wrong shots | the wrong shots by window length and faults |
|---|---|---|---|---|
| SD6, two faults | 1,890 | 951 | 10 | 3 layers only, 8.0 dB |
| SI1000, two faults | 1,890 | 1,233 | 87 | 3 layers only, 1.6 to 6.4 dB |
| SD6, masked | 1,670 | 281 | 67 | 4 layers at 3 faults: 2, 8.0 dB. 4 layers at 4 faults: 15, 7 to 8 dB. 5 layers at 4 faults: 17, 8 to 31.5 dB. 6 layers at 5 faults: 33, $F=1/2$, 2.5 to 54 dB |
| SI1000, masked | 1,670 | 399 | 121 | 3 layers at 3 to 5 faults: 20, 0.3 dB. 4 layers at 3 faults: 12, 6.5 to 30 dB. 4 layers at 4 and 5 faults: 38, 5 to 30 dB. 5 layers at 4 faults: 31, 0.2 to 54 dB. 6 layers at 5 faults: 20, $F=1/2$, 6.5 to 54 dB |
| SD6, one mask short | 934 | 0 | 0 | |
| SI1000, one mask short | 934 | 0 | 0 | |

The counts hold. No two-fault window of four layers or more is accepted, the 5-layer windows need 4 faults and the
6-layer windows, which measure $\bar Z$ and give $F=1/2$, need 5. The scores are lower than a column weight per
column of the window would suggest, because the masked readouts are random in the outer code's eyes only through the
catalyst noise folded onto the controls. The three-fault sets in 4-layer windows reach 30 dB under SI1000, at the edge
of $G_{\rm op}$.

### Stuck control

The largest overlap of a control group with one of the 21 lightest $\hat X_L$ (weight 5) is $g_X=2$, so the stuck
control costs $2+d_X^{\rm cat}-g_X=5$ faults. For the groups that reach it we force an X on the group's control right
after its fan-out (stick) and another right before its unfan (unstick, so the flag stays silent), alone and with an
$\hat X_L$ completion of either power on the other three qutrits of that support right after the layer, in the first
and the last layer of each gate, 20,000 shots per set (`checks/stuck.*`), as follows:

| layer | set | SD6, accepted of 20,000 | wrong | SI1000, accepted of 20,000 | wrong |
|---|---|---|---|---|---|
| gate 1, layer 1 | stick and unstick | 28 | 0 | 25 | 0 |
| gate 1, layer 1 | with a completion, either power | 24 and 25 | 0 | 0 | |
| gate 1, layer 6 | stick and unstick | 19 | 0 | 27 | 0 |
| gate 1, layer 6 | with a completion | 28 and 20 | all, $F=1/4$, 71.4 dB | 0 | |
| gate 2, layer 1 | stick and unstick | 13 | 0 | 22 | 0 |
| gate 2, layer 1 | with a completion | 25 and 29 | 19 each, $F=0$, 54 dB | 0 | |
| gate 2, layer 6 | stick and unstick | 736 | 0 | 704 | 0 |
| gate 2, layer 6 | with a completion | 736 | 0 | 0 | |

Under SD6 the five-fault set exists. An $\hat X_L$ completed after the last layer of gate 1 sits between the gates,
where neither the catalyst checks nor $\lambda$ see it, and the shot fails with $F=1/4$ and no detection event. Made
after a gate-1 layer the same error is corrected, and after the last gate-2 layer it is harmless. Under SI1000 no set
with a completion was accepted in 20,000 shots, so there its acceptance is below about $10^{-4}$ per set, as the review
found for pass72. The SI1000 term is therefore not shown to be reachable.

### Random pairs

`code/pairs72.py` draws 20,000 uniform pairs of faults on column qubits, copies and catalyst data qutrits, two shots
per pair, through the production decoder (`checks/pairs.*`), as follows:

| noise | locations near the column | pairs | accepted shots | distinct accepted pairs | wrong shots | distinct wrong pairs | scores |
|---|---|---|---|---|---|---|---|
| SD6 | 2,193 | 20,000 | 2,614 | 1,310 | 0 | 0 | |
| SI1000 | 5,300 | 20,000 | 2,931 | 1,468 | 2 | 1 | 0.0 dB, a tie |

pass72 had 3 failing pairs under SD6 and 2 under SI1000, all bracketed flips at $-28.7$ to 1.4 dB. Here the one
failing pair, a two-qubit gate fault and a single X fault near the column, is a decoder tie.

## Noiseless check

`code/noiseless72.py` runs the engine's zero mode on 2,000 shots per PIR, every random ideal outcome drawn (seed
220010), and sends the rows through tl2s, the joint mirror, GARI-NMS-8 and the forced gap (`checks/noiseless.jsonl`),
as follows:

| PIR | engine violations | engine min $F$ | accepted, $\lambda=1$ | tl2s, final syndrome zero, no PS | mirror syndromes nonzero | GARI corrections | min $F$ after decoding | forced gap of the zero syndrome |
|---|---|---|---|---|---|---|---|---|
| p72b_SD6_0.0005 | 0 | 0.9999999999999998 | 2000 | 2000, 2000, 2000 | 0 | 0 | 1.0000000000000002 | 89.5 dB |
| p72b_SD6_0.001 | 0 | 0.9999999999999998 | 2000 | 2000, 2000, 2000 | 0 | 0 | 1.0000000000000002 | 71.4 dB |
| p72b_SI1000_0.0005 | 0 | 0.9999999999999998 | 2000 | 2000, 2000, 2000 | 0 | 0 | 1.0000000000000002 | 90.5 dB |
| p72b_SI1000_0.001 | 0 | 0.9999999999999998 | 2000 | 2000, 2000, 2000 | 0 | 0 | 1.0000000000000002 | 72.4 dB |

Every shot is accepted with $\lambda=1$, every detector is 0, the mirror syndrome is empty, GARI predicts no correction
and $F=1$ to double precision. Every screening variant also passed the zero mode with 200 shots.

## Single faults

`code/single72.py` runs the engine's single mode on every location of the $10^{-3}$ PIR times every Pauli of its
channel, three shots per fault with different draws of the random ideal outcomes (seeds 220011 and 220012), abort on
post-selected detectors. Every shot that is not aborted goes through tl2s, the final syndrome and $\lambda$, and every
accepted shot through joint GARI-NMS-8, once per distinct syndrome. A fault fails if any of its accepted shots has
$1-F>10^{-6}$ after decoding. `single_fault.csv` holds the counts, as follows:

| PIR | faults | shots | accepted | post-selected detector | tl2s | final syndrome | $\lambda\ne1$ | accepted and wrong |
|---|---|---|---|---|---|---|---|---|
| SD6 $10^{-3}$ | 96,238 | 288,714 | 142,728 | 13,896 | 126,018 | 2,934 | 3,138 | 0 |
| SI1000 $10^{-3}$ | 159,333 | 477,999 | 283,023 | 19,980 | 166,074 | 4,176 | 4,746 | 0 |

No fault's verdict depends on the draw, and no single fault is kept and wrong at any cut. The PIRs of one noise model
differ only in their rates, so the $5\times10^{-4}$ PIRs have the same verdicts.

## Yield census

`code/census72.py` sums $B=\sum_f (r_f/p)\Pr[f\text{ rejected}]$ over the single-fault files, as the review's
`census72.py` did for pass72 (`checks/census.*`). $B$ does not depend on $p$, as follows:

| part | $B$, SD6 | share | $B$, SI1000 | share | pass72 $B$, SD6 | pass72 $B$, SI1000 |
|---|---|---|---|---|---|---|
| catalyst data | 679.0 | 40% | 724.1 | 38% | 1344 | 1225 |
| catalyst cycles, data and ancilla gates | 435.7 | 26% | 435.7 | 23% | 460, TSUM blocks | 460 |
| Steane factories | | | | | 840 | 1626 |
| copies and flags | 249.6 | 15% | 350.1 | 18% | 352 | 378 |
| CC gates | 173.1 | 10% | 173.1 | 9% | 222 | 222 |
| column qubits | 135.9 | 8% | 127.4 | 7% | 187 | 165 |
| catalyst ancillas | 19.0 | 1% | 88.4 | 5% | | 37 |
| outer ancillas | 11.2 | 1% | 12.4 | 1% | 19 | 21 |
| outer data | 0 | | 0 | | 0 | 0 |
| total | 1703.5 | | 1911.3 | | 3424 | 4134 |

By rejection reason, SD6 then SI1000, as follows:

| reason | SD6 | SI1000 |
|---|---|---|
| tl2s, a catalyst check deviates twice | 1171.9 (69%) | 1215.3 (64%) |
| post-selected detector (copy flags) | 339.0 (20%) | 445.4 (23%) |
| $\lambda\ne1$ | 150.3 (9%) | 137.1 (7%) |
| final catalyst X syndrome | 42.4 (2%) | 113.4 (6%) |

By stage, the catalyst preparation carries 118 (SD6) and 200 (SI1000), the final readout 15 and 103, and the gates the
rest. The SD6 census is 1,704, inside the review's estimate of 1,600 to 1,750 for fixes 1 and 3, although the colz
rounds were not in that estimate. $e^{-Bp}$ predicts 0.427 and 0.182 under SD6 and 0.385 and 0.148 under SI1000.

## Decoder, score and calibration

The decoder and the score are pass72's, run on the new circuits, as follows:

1. Joint mirror (`code/mirror72.py`, unchanged): one stim circuit of the qubit side with every outer detector, the copy
   flags and $\lambda$ as a noiseless virtual qubit with the prior $q_0$ of `code/qrule72.py`, and the catalyst noise
   folded onto the controls. Stim finds no detector-free mechanism that flips an observable on either PIR.
2. Joint GARI-NMS-8 (`code/gari72.py`, unchanged): two runs per shot, one per observable.
3. Score: the Tesseract forced gap of `code/tess72.py` (beam 8, two detector orders, three classes) behind the
   narrow-beam first stage of `code/stage1.py` (beam 2, threshold 40 dB). Rule a flags a shot when its cheap gap is
   below the threshold or GARI did not converge. Rule b adds the unforced Tesseract check of `code/stage1b.py`. A
   shot the stage does not flag is credited exactly $G_{\rm op}=30$ dB, so the boards are valid for every cut up to
   30 dB and measure each two-stage rule exactly. A failure the stage misses keeps its 30 dB and stays in every cut.

`code/cal72b.sh` ran one calibration chunk per point (seeds 220031 to 220034) and computed the full gap, all four
classes, of every row GARI gets wrong and of 100 random rows. `code/calib72.py` then compares the first stage with
it (`logs/calib72.log`, `out/cal/calib_summary.json`), as follows:

| point | attempts | accepted | rows (GARI failures + random) | full gap below 30 dB | of them GARI failures | flagged by stage 1 | misses | gaps of the GARI failures, dB | random rows: lowest, 5th percentile, median, dB |
|---|---|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 20,000 | 8,540 | 112 (12 + 100) | 14 | 12 | 16 | 0 | $-82.3$ to 14.4 | 26.4, 44.1, 85.1 |
| SD6 $10^{-3}$ | 40,000 | 7,236 | 172 (72 + 100) | 78 | 70 | 73 | 13 | $-55.2$ to 57.8, two above 30 | 2.8, 26.7, 57.3 |
| SI1000 $5\times10^{-4}$ | 20,000 | 7,529 | 107 (7 + 100) | 7 | 7 | 10 | 0 | $-88.2$ to 23.1 | 31.2, 56.0, 87.8 |
| SI1000 $10^{-3}$ | 40,000 | 5,626 | 134 (34 + 100) | 42 | 33 | 39 | 8 | $-106.7$ to 38.0, one above 30 | 15.0, 24.4, 59.6 |

The class with both observables flipped was the lightest of the other classes in 1 of 525 rows (SD6 $10^{-3}$), so
production computes three classes, as pass72 did, and its gap can overstate the full one in such rare rows. At $5\times10^{-4}$ the first stage misses nothing. At $10^{-3}$ it misses 13
of 78 and 8 of 42 rows below 30 dB, worse than in pass72, where it missed 2 of 5 at SI1000 $10^{-3}$ only. pass72
switched the stage off there and computed the full gap of every accepted shot. Here that would cost the full gap of
about 65,000 shots at the two $10^{-3}$ points, near 15 s each on these nodes with three classes, some 270 CPU hours.
We kept the stage on at 40 dB everywhere instead. The boards stay exact for the rule they measure, and
`code/failgap72.sh` computes the full gap of every production shot GARI gets wrong, so we know how many failures each
rule leaves unflagged and where they would have scored.

## Production

`code/prod72.sh` ran $2\times10^5$ attempts per point in four chunks of 50,000 (seeds 220101 to 220116) and decoded
every catalyst-accepted shot with joint GARI-NMS-8. `code/stage72.sh`, `code/stage1b.sh` and `code/failgap72.sh` then
scored each chunk. `code/score72.py` applies pass72's rules: yield per attempt, exact $F$ from the engine, failure
$1-F>10^{-6}$, $P$ the mean infidelity of the kept shots, cuts only between distinct scores, the 90% limit
$2.303/N_{\rm acc}$ when a cut keeps no failure, and no extrapolation. The boards are in
`out/prod/board_<rule>.<noise>.<p>.json` and `results.csv`. Rules a and b flag different shots but have the same
loosest cut, and neither reaches any target, so one row per point covers both, as follows:

| point | attempts | catalyst-accepted | loosest cut: yield, failures, $P$ | $P\le10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | qudit-rounds per attempt | per output, loosest cut |
|---|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 200,000 | 85,216 | 0.4261, $k=125$, $1.4\times10^{-3}$ | none | none | none | 1,948 | 4,572 |
| SD6 $10^{-3}$ | 200,000 | 36,551 | 0.1828, $k=402$, $1.1\times10^{-2}$ | none | none | none | 1,834 | 10,034 |
| SI1000 $5\times10^{-4}$ | 200,000 | 75,955 | 0.3798, $k=65$, $8.5\times10^{-4}$ | none | none | none | 2,295 | 6,042 |
| SI1000 $10^{-3}$ | 200,000 | 28,224 | 0.1411, $k=191$, $6.6\times10^{-3}$ | none | none | none | 2,277 | 16,139 |

The yields match $e^{-Bp}$ of the census to within 0.007. An attempt that aborts early costs less than the 2,077 and
2,314 qudit-rounds of a full one, so the volume per attempt sits below those.

### Why no cut reaches $10^{-5}$

The lowest $P$ any cut reaches (`code/extra72b.py`, `out/prod/extra.json`), as follows:

| point | rule | lowest $P$ | failures kept | cut | yield |
|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | a | $7.1\times10^{-5}$ | 6 | 28.5 dB | 0.4231 |
| SD6 $5\times10^{-4}$ | b | $5.9\times10^{-5}$ | 5 | 28.5 dB | 0.4231 |
| SD6 $10^{-3}$ | a | $1.3\times10^{-3}$ | 44 | 26.0 dB | 0.1737 |
| SD6 $10^{-3}$ | b | $9.5\times10^{-4}$ | 33 | 26.0 dB | 0.1737 |
| SI1000 $5\times10^{-4}$ | a | $4.0\times10^{-5}$ | 3 | 21.3 dB | 0.3791 |
| SI1000 $5\times10^{-4}$ | b | $1.3\times10^{-5}$ | 1 | 21.3 dB | 0.3790 |
| SI1000 $10^{-3}$ | a | $1.1\times10^{-3}$ | 29 | 22.2 dB | 0.1374 |
| SI1000 $10^{-3}$ | b | $7.3\times10^{-4}$ | 20 | 22.2 dB | 0.1374 |

Nearly every failure a cut keeps is one the first stage did not flag. It keeps its credited 30 dB and survives every
cut. `code/failgap72.sh` computed the full gap of every shot GARI gets wrong, so we know each miss exactly, as follows:

| point | flagged, rule a | flagged, rule b | GARI failures | unflagged, rule a | unflagged, rule b | full gaps of the rule-b misses | unflagged validation shots below 30 dB |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 1,325 (1.6%) | 1,327 (1.6%) | 125 | 6 | 5 | 0.2 to 21.4 dB | 2 of 120 |
| SD6 $10^{-3}$ | 4,543 (12.4%) | 4,558 (12.5%) | 402 | 38 | 27 | 0.1 to 36.8 dB | 5 of 120 |
| SI1000 $5\times10^{-4}$ | 730 (1.0%) | 732 (1.0%) | 65 | 3 | 1 | 7.4 dB | 0 of 120 |
| SI1000 $10^{-3}$ | 2,377 (8.4%) | 2,388 (8.5%) | 191 | 28 | 19 | $-2.0$ to 65.9 dB | 2 of 120 |

Two things keep $P$ above $10^{-5}$, as follows:

1. First-stage misses. The calibration found none at $5\times10^{-4}$, but it had only 12 and 7 failures there.
   Production has 125 and 65, and the stage misses 5 and 1 of them under rule b. The cheap gaps of the misses run
   from 40 to 257 dB, far above their full gaps, so the narrow beam missed the light solutions of the right class.
   One unflagged failure is already $1.2\times10^{-5}$ at SD6 $5\times10^{-4}$, so a single miss blocks the
   target.
2. Confident failures at $10^{-3}$. Ten SD6 failures and three SI1000 failures have full gaps of 30 dB or more, up to
   39.1 and 65.9 dB. All have $F=0$ and 19 to 62 detection events, so they are many-fault events that the decoder
   explains with a lighter wrong class. No cut at or below $G_{\rm op}$ can remove them, whatever the first stage
   does. At $5\times10^{-4}$ the highest full gap of any failure is 28.5 dB (SD6) and 21.2 dB (SI1000). In pass72 no
   failure scored above 20.6 dB.

### What the full gap on every shot would give

The full gap of every shot would cost about 400 CPU hours over the four points at the cost per flagged shot, so we
did not compute it. We can
still estimate what it would give. The failure side is exact, because every failure has its full gap. The yield side
is exact for the flagged shots and estimated for the rest from the validation sample of `code/stage72.sh`, 30
unflagged shots per chunk with their full gap. For each point we take the loosest cut with estimated $P\le10^{-5}$,
which is the cut just above the highest failure, as follows:

| point | cut | failures kept | estimated yield, 90% range | validation shots below the cut | $P_{90}$ | qudit-rounds per output |
|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 28.5 dB | 0 | 0.420 (0.407 to 0.423) | 1 of 120 | $2.7\times10^{-5}$ | 4,600 |
| SD6 $10^{-3}$ | 39.1 dB | 0 | 0.143 (0.133 to 0.150) | 14 of 120 | $8.1\times10^{-5}$ | 12,800 |
| SI1000 $5\times10^{-4}$ | 21.2 dB | 0 | 0.379 (0.370 to 0.379) | 0 of 120 | $3.0\times10^{-5}$ | 6,100 |
| SI1000 $10^{-3}$ | 66.0 dB | 0 | 0.059 (0.049 to 0.070) | 65 of 120 | $1.9\times10^{-4}$ | 38,000 |

These are estimates, not boards. The cuts were chosen after seeing the failures, each $10^{-3}$ cut rests on a single
failure, and with $2\times10^5$ attempts no cut can push $P_{90}$ below $10^{-5}$, since that needs more than 230,000
kept shots. At $5\times10^{-4}$ the cut costs almost nothing. Every failure sits below 28.5 dB, while 95% of the
validation shots score above 51 dB. At $10^{-3}$ the failures and the good shots overlap, and the 5th percentile of
the validation shots is 35 dB (SD6) and 37.5 dB (SI1000), below the highest failures.

### Comparison

pass72's rows are its rule b boards (`studies/BB/pass72/results.csv`). The surface design rows are the final boards of
`notes/catalyst-vs-cultivation-2026-10-18.md` at $P\le10^{-5}$, as pass72 quoted them. The review predicted the
SD6 yield of fixes 1 and 3 from $B\approx1{,}600$ to 1,750 (`studies/BB/pass72/REVIEW.md`), as follows:

| point | pass72b, loosest cut: yield, $P$ | pass72b, $P\le10^{-5}$ | pass72b, full-gap estimate at $P\le10^{-5}$ | pass72, loosest cut: yield, $P$ | pass72, $P\le10^{-5}$ | surface design, $P\le10^{-5}$ | review prediction | qudit-rounds per output: pass72b loosest, pass72 loosest, surface |
|---|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 0.4261, $1.4\times10^{-3}$ | none, lowest $5.9\times10^{-5}$ | 0.42 | 0.1809, $4.9\times10^{-4}$ | none | 0.7231 | 0.43 | 4,572, 52,800, 3.0k to 3.2k |
| SD6 $10^{-3}$ | 0.1828, $1.1\times10^{-2}$ | none, lowest $9.5\times10^{-4}$ | 0.14 | 0.0330, $4.2\times10^{-3}$ | none | 0.4356 | 0.18 | 10,034, 347,000, 4.1k to 6.3k |
| SI1000 $5\times10^{-4}$ | 0.3798, $8.5\times10^{-4}$ | none, lowest $1.3\times10^{-5}$ | 0.38 | 0.1166, $3.6\times10^{-4}$ | 0.1166, $k=0$, $P_{90}=9.9\times10^{-5}$ | 0.6998 | not given, $e^{-Bp}=0.385$ | 6,042, 82,500, 3.3k to 3.5k |
| SI1000 $10^{-3}$ | 0.1411, $6.6\times10^{-3}$ | none, lowest $7.3\times10^{-4}$ | 0.06 | 0.0125, $2.4\times10^{-3}$ | 0.0125, $k=0$, $P_{90}=9.2\times10^{-4}$ | 0.4300 | not given, $e^{-Bp}=0.148$ | 16,139, 975,000, 4.7k to 5.6k |

What the comparison says, as follows:

1. The yield is what the review predicted. Under SD6 the census gives $B=1{,}704$ and the pass keeps 0.426 and
   0.183, against the predicted 0.43 and 0.18. That is 2.4 and 5.5 times pass72 under SD6 and 3.3 and 11 times under
   SI1000.
2. The yield gain came with worse outer decoding. GARI's $P$ at the loosest cut is 2.3 to 2.9 times pass72's at every
   point. We lean to the dropped round inside each gate as the cause. It measured 33 of the 36 X checks, nearly every
   failure has $F=0$, and in screening, dropping the round between the gates as well raised GARI's failure rate about
   four times.
3. At $5\times10^{-4}$ the gap to the surface design is the yield, 0.42 against 0.72 under SD6 and 0.38 against 0.70
   under SI1000, if the score could use the full gap on every shot. The volume per output would then be 4,600 and
   6,100 qudit-rounds against 3,000 to 3,500. At $10^{-3}$ the gap is wide whatever the score. The yield is 0.18 at best against
   0.44, and 0.14 or less once the confident failures are cut.

## Cost per shot

CPU per shot as the scripts record it, on hertz and glaser cores at nice 10 (`code/cost72b.py`, `out/prod/cost.json`),
as follows:

| point | engine, attempts per s | GARI-NMS-8, two runs, ms per accepted shot | stage 1, s per accepted shot | stage 1b, s per accepted shot | Tesseract forced gap, s per flagged shot | whole chain, s per accepted shot |
|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 11,416 | 44 | 0.24 | 0.08 | 5.1 | 0.44 |
| SD6 $10^{-3}$ | 8,994 | 74 | 0.37 | 0.30 | 6.9 | 1.60 |
| SI1000 $5\times10^{-4}$ | 7,935 | 44 | 0.27 | 0.09 | 6.4 | 0.46 |
| SI1000 $10^{-3}$ | 5,797 | 84 | 0.41 | 0.37 | 8.5 | 1.58 |

The engine runs 3.2 to 3.8 times as many attempts per second as in pass72, since the circuit has a third of the noise
locations. The first stage costs about what it cost in pass72, five times GARI-NMS-8. At $10^{-3}$ it flags 12%
(SD6) and 8% (SI1000) of the shots, so the forced gaps of the flagged shots dominate, 0.9 and 0.7 s per accepted
shot. The whole chain costs 0.44 to 1.6 s per accepted shot, against 0.5 to 5.7 s in pass72.

## Departures from the plan, and why

1. The plan suggested a cycle after every second layer and a Z-only cycle at the end for $c\ge4$. That gives $c=4$
   but leaves a three-fault half-cancelled set with $F=1/2$, so we run five cycles per gate instead ($c=5$).
2. Five control groups of three, as asked, with $g_X=2$ rather than 3. It costs nothing and lifts the stuck-control
   term to 5.
3. One soft preparation cycle instead of the surface design's two strict ones under SD6, chosen in screening. The
   single-fault test covers it.
4. SI1000 copies: two pools of four reused copies, reset just before first use, instead of pass72's one pool per
   layer reset at tick 0.
5. The first layer of each gate uses the preparation round or the round between the gates as its colz round
   (window 2 ticks), and the round between the gates also closes the last layer of gate 1. Separate rounds there
   would idle the catalyst for about 6 ticks each.
6. `code/review/brk_coef.py` ends the windows at Z-check interactions, not at any non-copy CNOT, so that an X-check
   CNOT next to a layer does not cut the window short.
7. The single-fault test decodes each distinct syndrome once. Its first start, which decoded every shot, was stopped
   after 12 minutes (PIDs in `logs/pids.txt`) and rerun with the same seeds.
8. Production runs four chunks of 50,000 per point instead of two of 100,000, for parallel decoding.
9. Two scripts failed on their first run and were fixed and rerun with the same seeds. The masked window test placed
   no masks (a name comparison), and the SI1000 stuck-control test looked for CX gates where SI1000 has H CZ H. The
   stage scripts edited from the laptop had Windows line endings and failed at once on their first start. No engine
   work was lost in any of these.
10. The first stage stays on at $10^{-3}$, where pass72 switched it off, because the full gap of every shot would
    have cost about 270 CPU hours there. The boards therefore measure the two-stage rule, and
    `code/failgap72.sh` gives the full gap of every failure.
11. While another job used glaser, we stopped one of its three stage runners by PID for about two hours and started a
    new one when the job ended (`logs/pids.txt`). The line that runner held ran to the end, so no work was lost.
12. `code/extra72b.py` adds numbers the plan did not ask for: the lowest $P$ of each board, every first-stage miss,
    and the full-gap estimate. The estimate is labelled as such and is not a board.

## What surprised us

1. A cycle after every second layer and a Z-only cycle at the end, the plan's example for $c\ge4$, leaves the fault
   distance at 3. The half-cancelled set with the error placed before gate 2 and its inverse placed before the last
   two readouts needs $c-1$ faults, not $c$. The LADDER's N1 count misses this cheaper member. Five cycles per gate
   fix it.
2. Under SD6 the colz rounds cost no yield at all once the rest of the pass is placed around them. The first colz
   circuits lost about 30% at $10^{-3}$, all of it from the catalyst waiting.
3. Under SI1000, pass72's reused copy pools would have cost 1,263 of $B$ here, because 24 copies sat through every
   resonator tick from tick 0.
4. $A_4$ fell from 2,294 to 0.03 to 0.08, below the surface design's 3, while the three-fault bracketed members
   still score 30 to 63 dB and survive every cut we can use.
5. The loosest-cut failures of GARI rose about threefold against pass72, almost all with $F=0$. The round inside the
   gates that we dropped also measured 33 of the 36 X checks, so the X checks now see only the preparation, the round
   between the gates and the ideal final round.
6. At $10^{-3}$ some failures are confident. Ten SD6 and three SI1000 failures score 30 to 66 dB in the full gap,
   where pass72's highest failure scored 20.6 dB. At $5\times10^{-4}$ none scores above 28.5 dB.
7. The first stage, which missed nothing at $5\times10^{-4}$ in the calibration, misses 5 and 1 failures there in
   production. The calibration had only 12 and 7 failures to test it on.

## Open problems

1. The score. At $5\times10^{-4}$ the full gap alone would reach $P\le10^{-5}$ at almost the catalyst yield, but it
   costs 5 to 6 s per shot, and the narrow-beam first stage misses failures whose cheap gap is 40 to 257 dB. A cheap
   exact lower bound on the gap, or a first stage that cannot overrate a class it failed to search, is needed. A
   larger calibration (about 100 failures per point) would at least measure the miss rate before production.
2. The outer decoding at $10^{-3}$. The X checks are measured three times in the pass. A non-straddling X round
   inside each gate, as pass72 had, would likely cut the $F=0$ failures and the confident ones, at the cost of
   catalyst life that the census can price.
3. The three-fault bracketed sets score above $G_{\rm op}$. A check that reads the column through a copy during its
   layer would remove the whole family, as pass72's report said. Nothing like it has been built. At $A_3\approx1$
   they do not limit this pass.
4. The SI1000 colz rounds still add nine reset or measure ticks. Rounds that share their ancilla measurement with
   the catalyst cycles by construction, not by search, would remove most of the 20% they cost.
5. No enumeration excludes three-fault sets outside the classes we built, so 4 is an upper bound on the fault
   distance and a lower bound only within those classes.

## Files

Everything is in `studies/BB/pass72b`, as follows:

1. `code/`: copies of pass72's code and the review's scripts, changed where noted in their docstrings.
   `build72.py` (colz rounds, cycle patterns, explicit groups, the SI1000 alignment and copy knobs) and `mkpir.py`
   build the PIRs. `accept72.py` is tl2s. `mirror72.py`, `gari72.py` with `libgari72.so`, `tess72.py`, `stage1.py`,
   `stage1b.py`, `gap72.py` and `dec72.py` decode, unchanged. `single72.py`, `census72.py`, `noiseless72.py`,
   `classes72b.py`, `force72.py`, `pairs72.py`, `review/brk.py` and `review/brk_coef.py` test. `varcmp.py`,
   `screen_all.sh`, `screen_table.py`, `cadence_weights.py`, `timeline.py`, `rmticks.py` and `rmwho.py` screen.
   `run_engine.sh`, `prod72.sh`, `stage72.sh`, `stage1b.sh`, `failgap72.sh`, `cal72b.sh`, `calib72.py`, `runq72.sh`,
   the queue files and `stage_thr.txt` ran calibration and production. `score72.py`, `vol72.py`, `tables72b.py`,
   `mdtables72b.py`, `extra72b.py` and `cost72b.py` score.
2. `pir/`: the four production PIRs with their side files.
3. `checks/`: noiseless, census, bracket, coefficient, $\hat Z_L$, window, stuck-control and pair outputs.
4. `out/single/`: single-fault files. `out/cal/`: calibration chunks and gaps. `out/prod/`: production chunks,
   decodes, stages, gaps, the boards `board_<rule>.<noise>.<p>.json`, `extra.json`, `cost.json` and
   `stage_stats.json`. `out/devcensus/` and `out/quickcensus/`: census runs on development circuits.
5. `logs/`: screening (`screen_v1.jsonl` to `screen_v7.jsonl`, `screen_table.txt`), builds, single-fault, queue,
   scoring (`score72.log`, `extra72b.log`, `mdtables72b.log`, `cost72b.log`) and development logs, `pids.txt` with
   every process.
6. `tmp/`: the screening builds (`var/`, `cand/`), the variant lists `variants1.txt` to `variants7.txt` that
   `screen_all.sh` read, and the small scripts of the development runs.
7. `seeds.txt`: the seed ledger, 220001 onward.
8. `STATUS.md`: the running log. `results.csv`, `single_fault.csv`, this report.

