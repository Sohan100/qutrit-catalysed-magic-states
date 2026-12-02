# Native catalyst pass on the [[72,12,6]] bivariate bicycle code

Step 4 of `notes/BB_PLAN.md`, Oct 26 and 27 2026. The magic state is made in logical qubit 0 of $[[72,12,6]]$ and
stays there. Nothing is handed to a surface code. Everything lives in `studies/BB/pass72`.

**Review of Oct 27** (`REVIEW.md`). An independent review recomputed the production numbers below and found them exact.
It corrected four statements, as follows:

1. The fault distance is at most 4. The bracketed class proves that bound, but nothing here proves 4 is also a lower
   bound. Under SI1000 the LADDER's stuck-control term gives 3, and forced runs only bound that class below about
   $10^{-4}$ acceptance per set.
2. Our reason for passing over the $5\times3$ catalyst is wrong. A $\hat Z_L$ plus one control flip that persists never
   fails, because the outer checks see the leftover data error. The cheapest failing $\hat Z_L$ set costs
   $d_Z^{\rm cat}+2=5$, so the $5\times3$ catalyst keeps $d_{\rm eff}=4$.
3. A check after every layer is not needed. Our own screening puts the half-cancelled class at 5 faults with a doubled
   check after every second layer.
4. The "6 of $2\times20{,}000$" failing pairs are 6 failing shots from 3 distinct pairs under SD6, and 4 shots from 2
   pairs under SI1000.

The review also found that the low yield is not fundamental to a BB outer code. The catalyst and its Steane factories
carry 84% of $B$ under SD6. Its ranked fixes, led by the $5\times3$ catalyst at an estimated $B\approx2100$, are in
`REVIEW.md`.

## Answer

We built the pass, checked it noiselessly and against every single fault, decoded it jointly with GARI-NMS-8 and
scored it with the Tesseract forced gap behind a cheap first stage. It does not compete with the surface design or with
cultivation, as follows:

1. Yield. At $p=5\times10^{-4}$ the pass keeps 0.181 of the attempts under SD6 and 0.117 under SI1000 at its loosest
   cut, against 0.70 to 0.72 for the surface design and for cultivation at $P\le10^{-5}$. At $10^{-3}$ it keeps 0.033
   and 0.0125. The catalyst sets the yield: its 19 data qutrits live through the whole pass and nearly every catalyst
   fault rejects the attempt.
2. Infidelity. GARI-NMS-8 leaves $P=4.9\times10^{-4}$ and $3.6\times10^{-4}$ at $5\times10^{-4}$ and $4.2\times10^{-3}$
   and $2.4\times10^{-3}$ at $10^{-3}$. Every failure we found has a full forced gap of at most 20.6 dB, and a cut at 6.6 dB or less
   removes all of them at both SI1000 points. Under SD6 the first stage leaves one near-tie failure unflagged at
   $5\times10^{-4}$ and two at $10^{-3}$, so no cut there reaches $P\le10^{-5}$ on these samples.
3. Volume. About $10^4$ qudit-rounds per attempt, three quarters of it in the Steane factories, so $5\times10^4$ to
   $10^6$ per output against $3\times10^3$ to $6\times10^3$ for the surface design and $7\times10^3$ to $1.3\times10^4$
   for cultivation.
4. Fault distance. It is 4, not the 6 the plan expected. Faults on a column qubit just before and just after its layer
   flip that layer's controls and leave nothing for the outer checks or for $\lambda$ when done in both gates. This
   class is in every pass of this family. A second class, catalyst errors cancelled in one parity class only, forced a
   catalyst check after every layer, which is what costs the yield.

## Design

### Outer code, logical and schedule

The outer code is $[[72,12,6]]$ of `studies/BB/baseline/bbcodes.py`. The magic state goes into logical 0 of the
symplectic basis in `logicals_72.json`,
$$\bar Z=Z_7Z_8Z_9Z_{10}Z_{27}Z_{29},\qquad \bar X=X_8X_{22}X_{30}X_{46}X_{54}X_{68}.$$
Both have weight 6, and the six column qubits carry the $w=6$ branch bits. The other eleven logical qubits stay in
$|+\rangle$ and are never controlled. Nine X checks meet the column, each in two column qubits. We run the layers in
the order $7,8,27,9,10,29$, which leaves 3 of these 9 checks straddling the first three columns instead of 5, so the
outer round in the middle of each gate measures 33 of the 36 X checks.

Every outer round uses the depth-7 CNOT schedule of Bravyi et al., Table 5, as `studies/BB/baseline/bbcircuit.py` writes
it. A full round takes 8 ticks. The X ancillas reset in the tick of CNOT layer 0, the Z ancillas measure in the tick of
CNOT layer 6, and the Z ancillas of the next round reset in the tick that measures the X ancillas. `code/outer72.py`
extends a copy of `gadgets/outer.py` with this layout and with `bb72_code()`, and `code/build72.py` extends a copy of
`protocols/build.py` with the outer spec `bb72:<j>`. No shared protosim file was changed.

### Catalyst

The catalyst is the qutrit code $[[19,1,6]]_3$ with Steane error correction from four-encoder verified factories, the
catalyst of set 2a, in detect mode. We picked it over the $5\times3$ surface code because the $Z$ distance of the
catalyst matters too. A $\hat Z_L$ made before gate 1 plus one control flip between the gates leaves $\lambda=1$ and
turns the output into $\bar X|\omega^2\rangle$, so this class needs $d_Z^{\rm cat}+1$ faults, 4 for the $5\times3$
code and 7 for $[[19,1,6]]_3$. The class of bracketed control flips below caps the pass at 4 anyway, so in hindsight the
$5\times3$ code would reach the same fault distance with fewer qutrits. We did not test it.

The catalyst is checked by one merged Steane round after every layer. The qudit-level rule of `post/softcat_q.py`
decides acceptance: a qutrit flagged in one slot is tolerated as a readout error, a qutrit flagged in two slots
rejects the attempt, and $\lambda$ is read after the rule's weight-1 correction of the final string. A soft preparation
round precedes gate 1 and one Z-check cycle precedes the final readout.

### Copies and the outer cadence

Copies follow the current surface design. Under SD6 each layer has seven controls, the column qubit and six fresh
copies, each driving 2 or 3 catalyst qutrits, so a layer takes three ticks. The copies are measured right after the unfan
and their flags are post-selected, as in s8f. Under SI1000 each layer has three controls driving groups of 7, 6 and 6
qutrits. Each layer gets its own pool of two copies, reset as late as possible and measured in the next tick that
already measures qubits, as s10q shares measurement ticks. Seven controls cost more under SI1000 because every flag
measurement adds resonator idling, and the screening below confirms it.

The outer code gets two full preparation rounds, a round after the third layer of each gate that also measures the
non-straddling X checks, a full round between the gates and the noiseless final round. No outer detector is
post-selected. SI1000 uses the global resonator rule of the final boards.

Sizes of the main circuit, as follows:

| | SD6 | SI1000 |
|---|---|---|
| ticks, compiled | 137 | 284 |
| noise locations, factories included | 35,000 | 75,343 |
| peak qubits and qutrits in the main circuit | 145 and 57 | 153 and 57 |
| qutrits of the two offline factories | 152 | 152 |
| mirror DEM detectors, X-type and Z-type | 463, 210 and 253 | 415, 210 and 205 |
| mirror DEM mechanisms | 14,323 | 14,131 |

`code/mkpir.py` holds the knobs and builds `pir/p72_<noise>_<p>.pir`. The engine is `studies/R12R_rtcorr/engine/protosim_r12`.


### Screening

`code/screen_all.sh` rebuilds each variant on top of the final knobs and runs 6,000 attempts with seed 101
(`logs/screen_all.log`). The table gives the catalyst-level yield per attempt, the fraction of attempts that pass the
post-selected detectors, the catalyst rule and $\lambda$, before any outer decoding. The fault-distance column is the
number of faults of the half-cancelled class, as follows:

| variant | half-cancelled class | SD6 $5\times10^{-4}$ | SD6 $10^{-3}$ | SI1000 $5\times10^{-4}$ | SI1000 $10^{-3}$ |
|---|---|---|---|---|---|
| set-2a cadence, doubled check after every second layer, copies reused from six pools | 5 | | 0.011 | | |
| one doubled check per gate, no Z cycle before the readout | 1, fails single faults | | 0.335 | | |
| one doubled check per gate, Z cycle before the readout | 2 | 0.526 | 0.280 | 0.403 | 0.155 |
| doubled check after every second layer, three controls, no outer round inside the gates | 5 | 0.254 | 0.063 | | |
| check after every layer, three controls, no outer round inside the gates | 6 | 0.146 | 0.024 | | |
| the same with four controls | 6 | 0.197 | 0.035 | | |
| the same with seven controls | 6 | 0.234 | 0.047 | | |
| the same with outer rounds after layers 2 and 4 | 6 | 0.143 | 0.024 | | |
| check after every layer, outer round after layer 3, three controls | 6 | | | 0.120 | 0.011 |
| the same with four controls | 6 | | | 0.111 | 0.012 |
| the same with seven controls | 6 | | | 0.070 | 0.005 |
| final design | 6 | 0.176 | 0.032 | 0.120 | 0.011 |

The outer round after the third layer costs about a quarter of the SD6 yield, and in a 12,000-attempt decoding check
it cut the loosest-cut failures from 6 in 2,744 decoded shots to 3 in 2,130 at $5\times10^{-4}$ and from 9 in 561 to
none in 394 at $10^{-3}$, so we kept it.

## Fault distance

The plan's formula $d_{\rm eff}=\min(d_X^{\rm cat},d_{\rm out})$ gives 6 here. Two fault classes that it does not
count bring the pass down, and we found both with forced faults on the zero-rate twin of the SD6 $10^{-3}$ PIR
(`code/force72.py`). The terms, as follows:

| class | faults | evidence |
|---|---|---|
| $\hat X_L$ on the catalyst between the gates | $d_X^{\rm cat}=6$ | code distance |
| outer logical | $d_{\rm out}=6$ | code distance, and a weight-6 circuit logical in the depth-7 memory of `studies/BB/baseline` |
| $\hat Z_L$ before gate 1 plus one single-gate control flip | $d_Z^{\rm cat}+1=7$ | argument above |
| half-cancelled catalyst error | 6 with a check after every layer, 2 with one check point per gate | `logs/exp_halfcancel_old_and_final.log`, window test of `code/pairs72.py` |
| bracketed control flips | 4 | `logs/exp_bracket.SD6.0.001.log`, random pairs of `code/pairs72.py` |

So $d_{\rm eff}=4$.

Half-cancelled catalyst errors. A catalyst Pauli $E$ present while a layer acts becomes $E^{-1}$ in the branches where
that layer's control is 1, so after several layers it is $E^{\pm1}$ with the parity of their controls. A second fault
$E^{-1}$ after them cancels it in one parity class only. The catalyst rule rejects the other class, so the accepted
state is projected on that parity. Over all six layers of a gate the parity is $\bar Z$, the projection measures the
logical qubit and $F=1/2$. With one doubled check point per gate this takes two faults: 23 of 40 forced shots with
$X$ before gate 2 and $X^{-1}$ after it were accepted, all with $F=1/2$, and windows of four and five layers gave $Z$ on
four or five column qubits, which the decoder completes to $\bar Z$. With a check after every layer, an error that
lives through $k$ layers is flagged in $k-1$ rounds. The rule tolerates one flag, so a window of $k\ge3$ layers needs
$k-2$ more faults to hide its flags and leaves $Z$ on at most $k$ column qubits, and the cheapest way to $\bar Z$ again
needs six faults. In the forced test every window of three to six layers was rejected in all 40 shots.

Bracketed control flips. An $X$ on column qubit $r$ just before the fan-out of its layer and another just after the
unfan flip the controls of that layer only. Between two outer rounds the data error cancels, so the outer checks see
nothing. One such pair is a single-gate flip, which $\lambda$ rejects. A pair around the layer of each gate flips the
controls of both gates, $\lambda$ stays 1 and the output is $\bar X|\omega^2\rangle$, as follows:

| forced faults on column qubit 8, SD6 $10^{-3}$ | accepted of 30 | detection events | wrong |
|---|---|---|---|
| $X$ before and after its gate-1 layer | 0, all $\lambda\ne1$ | | |
| $X$ before and after its gate-2 layer | 0, all $\lambda\ne1$ | | |
| $X$ after its gate-1 layer and before its gate-2 layer | 30 | 6 | 30 |
| $X$ before gate 1 and after gate 2 | 30 | 6 | 0 |
| all four | 30 | 0 | 30 |
| the first three | 30 | 3 | 30 |

The four faults are an undetectable logical, so two of them give a decoder tie and three a confident wrong answer.
The same holds with the two pairs on different columns. No catalyst can see this class, because the controls are
consistent in each gate, and no outer round can, because the column is busy during its own layer. Closing it would
need checks that read the column through its copies during the layer. The surface design has the same class, where
its $d_X^{\rm cat}=3$ hides it.

### How we got to this cadence

The catalyst cadence changed twice, as follows:

1. One doubled check point per gate with all six layers pipelined gave the best catalyst yield, 0.53 at SD6
   $5\times10^{-4}$ and 0.28 at $10^{-3}$. Without a catalyst cycle before the final readout it failed the single-fault
   test on 1,728 faults: an $X$ on the catalyst after the Z extraction of the gate-1 check point lives through gate 2,
   measures $\bar Z$ and is flagged only once. The Z-check cycle before the final readout removed them.
2. With that cycle the single-fault test passed, but 8 of the 5,722 decoded shots of a calibration chunk at SD6
   $10^{-3}$ had $F=1/2$, a rate of $1.4\times10^{-3}$ that no decoder can fix. The forced test of the half-cancelled
   class showed the cause.
3. A check after every layer makes that class need six faults. We found the bracketed flips only after production had
   started, so we kept this cadence. A doubled check after every second layer would give five for the half-cancelled class,
   enough for $d_{\rm eff}=4$. In screening, with three controls and no outer round inside the gates, it kept 0.25 and 0.063
   of the SD6 attempts against 0.18 and 0.032 for the final design.

## Noiseless check

`code/noiseless72.py` runs the engine's `zero` mode on 2,000 shots per PIR, with every random ideal outcome drawn, and
sends the same rows through the catalyst rule, the joint mirror, GARI-NMS-8 and the forced gap. Results, as follows:

| PIR | shots | engine violations | engine min $F$ | catalyst rule accepts | mirror syndromes nonzero | GARI corrections | min $F$ after decoding | forced gap of the zero syndrome |
|---|---|---|---|---|---|---|---|---|
| p72_SD6_0.0005.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 80.2 dB |
| p72_SD6_0.001.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 62.1 dB |
| p72_SI1000_0.0005.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 81.7 dB |
| p72_SI1000_0.001.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 63.7 dB |

Every shot is accepted with $\lambda=1$, every detector is 0, the mirror syndrome is empty, GARI predicts no correction
and $F=1$ to double precision. The forced gap of the empty syndrome is the weight of the lightest logical class the
decoder can reach, and on every PIR it is far above the 30 dB operating cut.

`code/circdist72.py` searched the SD6 $10^{-3}$ mirror for its lightest undetectable logical with stim, exploring event
sets and mechanism degrees up to 4. It found one of weight 3: $X$ on column qubit 27 before its gate-1 layer, $X$ after
it, and the $\lambda$ prior mechanism. That mechanism stands for a catalyst event that hides a single-gate flip from
$\lambda$, which with $[[19,1,6]]_3$ takes several catalyst faults, so the physical distance is unaffected. It shows that
the prior $q_0$ of the current design's rule, about $p$ here, makes the decoder treat a gate-1 flip as nearly as cheap
as one fault. A smaller $q$ would fit this catalyst better, and the rule fixed it in advance.

## Decoder

### Joint mirror

`code/mirror72.py` builds one stim circuit of the qubit side of the pass with every detector of both types. It merges
the two sectors of `post/mirror.py`. From the X-sector settings that `post/softbb.py` used for set 2 it takes no window,
the rejection windows of each column during its own layers, observable 0 referenced to gate 1 and $\lambda$ as a
noiseless virtual qubit with an X error of probability $q$. From the Z sector it takes the catalyst noise folded onto
the controls, a $Z$ error on the control of every CC with half the error probability accumulated on its target, and
observable 1, $\bar X$. Stim builds the DEM without decomposition and finds no mechanism that flips an observable
without a detector. The output's logical exponents are $a=\bar z\cdot f_x\oplus\hat a$ and
$b=\bar x\cdot f_z\oplus\hat b$, with $\hat a,\hat b$ the decoder's predictions, and $F$ follows exactly from the
engine's $\psi$.

The prior of $\lambda$ follows the current design's rule in `studies/ORCH/cc/sweep/swplan.py`,
$$q_0=q_{\rm tuned}\,\frac{p}{p_{\rm tuned}},\qquad q_{\rm tuned}=9\times10^{-5}\ \text{(SD6)},\quad 1.4\times10^{-5}\ \text{(SI1000)},\quad p_{\rm tuned}=10^{-3},$$
which gives $4.5\times10^{-5}$ and $9\times10^{-5}$ under SD6 and $7\times10^{-6}$ and $1.4\times10^{-5}$ under SI1000.

### GARI-NMS-8

The benchmark's GARI-NMS C core stops when the rows of one detector type are satisfied and reads only the observables
carried by that type's block. We therefore run it twice per shot on the full DEM, once with the mirror's roles for
observable 0 and once with the roles swapped for observable 1, which is how the benchmark ran its X-basis memory. Each
run is a full joint decode of all detectors. `code/gari72.c` adds one entry point to the unchanged C core that returns
the selected member's error vector, and on 300 shots per run it reproduced the original function's predictions and
iteration counts exactly. The settings are the benchmark's: 400 iterations, normalisation 0.9921875, schedule 2,
8 members and iteration-based selection.

### Forced gap

`code/tess72.py` copies the DEM, adds one detector per observable and lets Tesseract decode each shot with the two
extra bits forced to a class. The score is the forced gap
$$\Delta=\min_{c\ne\hat c}W^*(c)-W^*(\hat c),$$
in dB, with $\hat c$ GARI's class and $W^*$ Tesseract's solution weight. The benchmark used $\min(W^*(\hat c),W)$ with
the base decoder's own weight $W$, which GARI does not provide on the DEM's mechanisms. Two more departures, both
forced by cost, as follows:

1. The benchmark's short preset, beam 15 with 16 detector orders, takes 40 to 100 s per shot on this DEM, because a
   forced class needs a path as long as a logical. We use beam 8 with two detector orders and a queue limit of
   $5\times10^4$. On the test rows of `logs/tess_cfg.log` it gave the same class weights as beam 15 with four orders,
   at about 4 to 6 s per shot.
2. Production decodes GARI's class and the two classes one observable away. The class with both observables flipped
   costs as much as the other two together, and on all 407 calibration rows it was never the lightest of the other
   classes.

### First stage

`code/stage1.py` repeats the three forced decodes with beam 2 and one detector order, at 0.3 to 0.4 s per shot, and
flags a shot when its cheap gap is below 40 dB or neither GARI run converged. A class whose cheap decode reports low
confidence counts as infinitely heavy. Every flagged shot gets the full gap. Every other shot is credited with
$\Delta=G_{\rm op}=30$ dB exactly, so no board below uses a cut above 30 dB.

We calibrated the stage on rows whose full gap we computed, every row GARI gets wrong plus about 100 random rows of a
calibration chunk per point, with all four classes (`code/calib72.py`, `out/cal/calib_summary.json`), as follows:

| point | calibration rows (GARI failures + random) | full gap below $G_{\rm op}$ | of them GARI failures | flagged by stage 1 | misses | gaps of the GARI failures, dB | random rows: lowest gap, 5th percentile, median, dB |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 101 (2 + 99) | 2 | 2 | 2 | 0 | -5.5, 3.5 | 45.3, 49.9, 80.2 |
| SD6 $10^{-3}$ | 103 (7 + 96) | 9 | 7 | 11 | 0 | -20.8, -20.8, -20.3, -7.7, -7.7, 0.0, 12.4 | 20.6, 38.7, 62.1 |
| SI1000 $5\times10^{-4}$ | 102 (2 + 100) | 2 | 2 | 2 | 0 | -24.3, -7.1 | 50.6, 56.8, 81.7 |
| SI1000 $10^{-3}$ | 101 (1 + 100) | 5 | 1 | 5 | 2 | -1.0 | 10.6, 35.7, 63.7 |

A narrow beam can miss light solutions in either class, so the cheap gap is not a bound. At SI1000 $10^{-3}$ it
missed 2 of the 5 rows below 30 dB, and beams 3 and 4 with up to four detector orders still missed a row at 28.9 dB
whose cheap gap stayed above 60 dB (`code/cmp_beams.py`). We switched the first stage off there and computed the full
gap of every accepted shot. Production adds two checks per chunk: the full gap of 30 random unflagged shots, and as a
diagnostic outside the score the full gap of every shot GARI gets wrong.

The first production chunk at SI1000 $5\times10^{-4}$ showed one wrong shot that the stage did not flag, with a cheap
gap of 133.7 dB and a full gap of $-7.7$ dB. An unforced Tesseract decode with the full settings disagreed with GARI's
class on that shot. We therefore score two rules, as follows:

1. Rule a, fixed before production: the cheap forced gap of `code/stage1.py`.
2. Rule b: rule a, or an unforced Tesseract decode whose class differs from GARI's (`code/stage1b.py`, 0.1 to
   0.6 s per shot).

Both boards below measure their two-stage rule exactly. A wrong shot that the first stage does not flag keeps the
credited 30 dB and stays in every cut. First-stage results in production, as follows:

| point | accepted shots | flagged, rule a | flagged, rule b | random unflagged shots checked | of them below 30 dB | GARI failures | unflagged by rule a, of them below 30 dB | unflagged by rule b, of them below 30 dB |
|---|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 36175 | 275 (0.76%) | 275 (0.76%) | 60 | 1 | 20 | 1, 1 | 1, 1 |
| SD6 $10^{-3}$ | 6600 | 396 (6.00%) | 398 (6.03%) | 60 | 0 | 32 | 3, 3 | 2, 2 |
| SI1000 $5\times10^{-4}$ | 23328 | 108 (0.46%) | 109 (0.47%) | 60 | 0 | 9 | 1, 1 | 0, 0 |
| SI1000 $10^{-3}$ | 2509 | 2509 (100.00%) | 2509 (100.00%) | 0 | 0 | 7 | 0, 0 | 0, 0 |

## Single faults

`code/single72.py` runs the engine's `single` mode on every location of a PIR, the offline factories included, times
every Pauli of its channel, one fault per shot. Shots with no detection event at all are the engine's strict
acceptances, and the engine reports none with $F<1-10^{-9}$. Every other shot goes through the catalyst rule and, if
accepted, through joint GARI-NMS-8. A fault fails if its shot is accepted with $1-F>10^{-6}$. `single_fault.csv` holds
the counts, as follows:

| PIR | faults | no detector, $F=1$ | decoded right | aborted | catalyst rule | $\lambda\ne1$ | wrong |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 921256 | 777572 | 64308 | 6168 | 71896 | 1312 | 0 |
| SD6 $10^{-3}$ | 921256 | 777572 | 64308 | 6168 | 71896 | 1312 | 0 |
| SI1000 $5\times10^{-4}$ | 1168390 | 934089 | 115947 | 7348 | 109026 | 1980 | 0 |
| SI1000 $10^{-3}$ | 1168390 | 934089 | 115947 | 7348 | 109026 | 1980 | 0 |

No single fault fails at the loosest cut, so none fails at any cut. The two PIRs of one noise model differ only in their
rates, so their counts agree.

## Pairs of faults

`code/pairs72.py` checks pairs on the zero-rate twin of each $10^{-3}$ PIR, two shots per pair. The window test puts
$E\in\{X,Z,XZ\}$ on every catalyst data qutrit before its CC of the first layer of every window of consecutive layers
in both gates and $E^{-1}$ after its CC of the last layer, the half-cancelled class, 2,394 pairs. The random test draws
20,000 uniform pairs of faults on column qubits, copies and catalyst data qutrits. Results, as follows:

| PIR | test | pairs | shots | accepted shots | wrong | gaps of the wrong shots, dB |
|---|---|---|---|---|---|---|
| p72_SD6_0.001.pir | window | 2394 | 4788 | 1215 | 0 |  |
| p72_SD6_0.001.pir | random | 20000 | 40000 | 1909 | 6 | -4.5, 0.0, 1.4 |
| p72_SI1000_0.001.pir | window | 2394 | 4788 | 1245 | 0 |  |
| p72_SI1000_0.001.pir | random | 20000 | 40000 | 1949 | 4 | -28.7, 1.4 |

Every failing random pair is a pair of single-gate flips whose bracketing partners explain the same syndrome with the
other value of observable 0, the class of bracketed flips. Their forced gaps lie between $-28.7$ and $+1.4$ dB
(`out/pairs/*.failgaps.json`), so every cut above 2 dB removes them.

## Production

`code/prod72.sh` ran $2\times10^5$ attempts per point in two chunks of $10^5$, seeds 210101 to 210108, decoded every
catalyst-accepted shot with joint GARI-NMS-8 and scored it with `code/score72.py`. The rules of
`src/shared/c25/COMMON.md` apply: yield per attempt, exact $F$ from the engine, failure $1-F>10^{-6}$,
$P$ the mean infidelity of the kept shots, cuts only between distinct score values, and the 90% limit
$2.303/N_{\rm acc}$ where a cut keeps no failure. The comparison rows come from the final boards of
`notes/catalyst-vs-cultivation-2026-10-18.md`, which include growth into an $11\times11$ code. Cultivation's volume
per output is its volume per attempt from `studies/ORCH/cc/sweep/cultvol/ev.json` divided by its yield. Results, as
follows:

| setting | rule | attempts | loosest cut: yield, P | $P\le10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | qudit-rounds per output at the loosest cut |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$, native pass | a | 200000 | 0.1809, k=20, P $4.9\times10^{-4}$ | none | none | none | 5.28e+04 |
| SD6 $5\times10^{-4}$, native pass | b | 200000 | 0.1809, k=20, P $4.9\times10^{-4}$ | none | none | none | 5.28e+04 |
| SD6 $5\times10^{-4}$, surface design | | | | 0.7231, k=56 | 0.6853, k=11 | 0.6743, k=4 | 3.0k-3.2k |
| SD6 $5\times10^{-4}$, cultivation $d_1=3$ | | | | 0.7126 | 0.6752 | 0.6424 | 7.36e+03 / 7.77e+03 / 8.16e+03 at the three targets |
| SD6 $10^{-3}$, native pass | a | 200000 | 0.0330, k=32, P $4.2\times10^{-3}$ | none | none | none | 3.47e+05 |
| SD6 $10^{-3}$, native pass | b | 200000 | 0.0330, k=32, P $4.2\times10^{-3}$ | none | none | none | 3.47e+05 |
| SD6 $10^{-3}$, surface design | | | | 0.4356, k=15 | 0.3499, k=3 | 0.2881, k=1 | 4.1k-6.3k |
| SD6 $10^{-3}$, cultivation $d_1=3$ | | | | 0.3950 | none | none | 1.02e+04 / none / none at the three targets |
| SI1000 $5\times10^{-4}$, native pass | a | 200000 | 0.1166, k=9, P $3.6\times10^{-4}$ | none | none | none | 8.25e+04 |
| SI1000 $5\times10^{-4}$, native pass | b | 200000 | 0.1166, k=9, P $3.6\times10^{-4}$ | 0.1166, k=0, $P_{90}$ $9.9\times10^{-5}$ | 0.1166, k=0, $P_{90}$ $9.9\times10^{-5}$ | 0.1166, k=0, $P_{90}$ $9.9\times10^{-5}$ | 8.25e+04 |
| SI1000 $5\times10^{-4}$, surface design | | | | 0.6998, k=53 | 0.6939, k=15 | 0.6530, k=4 | 3.3k-3.5k |
| SI1000 $5\times10^{-4}$, cultivation $d_1=3$ | | | | 0.6971 | 0.6710 | 0.6373 | 7.27e+03 / 7.55e+03 / 7.95e+03 at the three targets |
| SI1000 $10^{-3}$, native pass | a | 200000 | 0.0125, k=7, P $2.4\times10^{-3}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 9.75e+05 |
| SI1000 $10^{-3}$, native pass | b | 200000 | 0.0125, k=7, P $2.4\times10^{-3}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 9.75e+05 |
| SI1000 $10^{-3}$, surface design | | | | 0.4300, k=24 | 0.3906, k=6 | 0.3555, k=2 | 4.7k-5.6k |
| SI1000 $10^{-3}$, cultivation $d_1=3$ | | | | 0.4110 | 0.2920 | none | 9.33e+03 / 1.31e+04 / none at the three targets |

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
   cuts that remove every flagged failure keep 98.5% to 99.9% of the catalyst-accepted shots.
2. The failures GARI makes are near ties and outright wrong classes, all with full gaps of 20.6 dB or less, so the
   forced gap separates them well. The near ties are also where the narrow-beam first stage fails.
3. The volume per output is 7 to 100 times cultivation's. Three quarters of it is the Steane factories, which
   produce two verified blocks for each of the 14 catalyst rounds of an attempt.

## Cost per shot

CPU per accepted shot on one Haswell core at nice 19, as follows:

| point | engine, attempts per s | GARI-NMS-8, two runs, ms per accepted shot | stage 1, s per accepted shot | stage 1b, s per accepted shot | Tesseract, s per flagged shot |
|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 3020 | 51 | 0.30 | 0.08 | 3.6 |
| SD6 $10^{-3}$ | 2516 | 95 | 0.40 | 0.27 | 5.7 |
| SI1000 $5\times10^{-4}$ | 2257 | 52 | 0.33 | 0.09 | 4.3 |
| SI1000 $10^{-3}$ | 1802 | 94 | off | off | 5.6 |

With the engine's time per attempt divided by the yield, the whole chain costs about 0.5 s per accepted shot at
$5\times10^{-4}$, 1.1 s at SD6 $10^{-3}$ and 5.7 s at SI1000 $10^{-3}$, where every shot gets the full gap. The
narrow-beam first stage costs four to six times GARI-NMS-8, and a full forced gap costs 60 to 85 times GARI. The volume per
attempt is 9,600 qudit-rounds at $5\times10^{-4}$ and 11,500 to 12,200 at $10^{-3}$. The main circuit alone accounts
for 2,300 to 2,800 of it.

## Departures from the plan, and why

1. The fault distance is 4, not 6. The bracketed control flips cap every pass of this family at 4, whatever the outer
   code and the catalyst. We kept $[[19,1,6]]_3$, chosen for $d_{\rm eff}=6$ before we found the class.
2. The catalyst is checked after every layer instead of the current design's every third layer, because the
   half-cancelled class gives $F=1/2$ from two faults when a whole gate runs between two checks.
3. SD6 runs seven controls per layer, not three, because three-tick layers shorten the catalyst's life. SI1000 keeps
   three, because each extra flag measurement costs resonator idling there.
4. The production decoder runs GARI-NMS-8 twice per shot, once per observable, since its C core checks convergence and
   reads observables for one detector type only.
5. The forced gap uses beam 8 with two detector orders instead of the benchmark's short preset, decodes three of the
   four classes, and takes Tesseract's own weight in GARI's class. The short preset costs 40 to 100 s per shot here.
6. The first stage is a narrow-beam forced gap. It is switched off at SI1000 $10^{-3}$, where it missed shots on the
   calibration set, and rule b adds an unforced Tesseract class check after the first chunk showed a miss.
7. Production is $2\times10^5$ attempts per point, the minimum asked for. The full gap at SI1000 $10^{-3}$ and the
   narrow-beam stage everywhere took most of the CPU.
8. `studies/ORCH/cc/figs/vs_p_prelim_numbers.txt` does not exist on the cluster. The surface design's numbers come from the
   final boards in `notes/catalyst-vs-cultivation-2026-10-18.md`, which include growth into an $11\times11$ code,
   and cultivation's from the same boards with its volume per attempt from `studies/ORCH/cc/sweep/cultvol/ev.json`.
9. The volume charges every attempt that the catalyst rule, $\lambda$ or the cut rejects with the whole pass, and it
   charges every attempt of the offline factories. The rule could stop an attempt at its second catalyst flag, so the
   volumes are upper bounds.
10. Two scripts that ran in production were rewritten while they ran, which we caught. The first-stage runs of the two
    SD6 $5\times10^{-4}$ chunks started with a first version that also flagged every low-confidence class, about 30%
    of the shots. We recomputed their flags from the saved cheap gaps with the final rule, and kept the old flags in
    the files as `flag_old_lowconf_rule`. `logs/pids.txt` records every start, stop and restart.

## Open problems

1. Closing the bracketed flips. The column can only be read during its layer through its copies, so a design that
   measures the outer Z checks of a column through one of its copies while the layer runs would remove the class.
   Nothing like it has been built.
2. A smaller catalyst. With $d_{\rm eff}=4$ the $5\times3$ surface catalyst reaches the same distance with 15 data
   qutrits and no factories, and a doubled check after every second layer is enough for the half-cancelled class.
3. The first stage. A narrow-beam forced gap is not a bound and missed shots. The unforced Tesseract check catches the
   misses we saw, but we have no proof that it catches all of them.
4. Statistics. $2\times10^5$ attempts give between 2,509 and 36,175 accepted shots per point, so the 90% limits stay
   far above $10^{-5}$ wherever no failure remains.
5. Yield. Even with every failure removed the pass keeps at most the catalyst's acceptance, 0.18 and 0.12 at
   $5\times10^{-4}$ and 0.033 and 0.013 at $10^{-3}$. A catalyst with 19 data qutrits that lives for the whole pass
   cannot do better in detect mode.

## Files

Everything is in `studies/BB/pass72`, as follows:

1. `code/`: `outer72.py`, `build72.py` and `mkpir.py` build the PIRs. `mirror72.py`, `gari72.py` with `gari72.c` and
   `libgari72.so`, `tess72.py`, `stage1.py`, `stage1b.py`, `gap72.py`, `dec72.py` and `accept72.py` decode.
   `score72.py`, `vol72.py`, `tables72.py` and `mdtables72.py` score. `single72.py`, `pairs72.py`, `force72.py`,
   `exp_halfcancel.py`, `exp_bracket.py`, `pairgap72.py`, `calib72.py`, `cmp_beams.py`, `noiseless72.py` and
   `circdist72.py` test. `varcmp.py` and `screen_all.sh` screen designs. `run_engine.sh`, `prod72.sh`,
   `stage72.sh`, `stage1b.sh`, `failgap72.sh`, `runq72.sh` and the queue files ran production.
2. `pir/`: the four PIRs with their side files. `pir_old/` holds the earlier one-check-per-gate PIRs.
3. `out/cal/`: calibration chunks, their decodes and gaps, `calib_summary.json`. `out/cal_obsolete_pir/`: the chunk
   of the earlier PIR used to find the half-cancelled class.
4. `out/prod/`: production chunks (`.jsonl.gz` rows, `.engine.json`), decodes (`.dec.npz`), first stages
   (`.stage1.npz`, `.stage1b.npz`), gaps (`.gap.npz`, `.gapb.npz`, `.valgap.npz`, `.failgap.npz`) and the boards
   `board_<rule>.<noise>.<p>.json`.
5. `out/single/`, `out/pairs/`: single-fault and pair results.
6. `logs/`: every log, `pids.txt` with every process, `screen_all.log`.
7. `seeds.txt`: the seed ledger. Calibration used 210002 to 210005 and production 210101 to 210108.
8. `results.csv`, `single_fault.csv`, this report.
