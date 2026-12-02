# Review of the native BB catalyst pass

Independent review of `studies/BB/pass72`, Oct 27 2026. We read `REPORT.md`, `results.csv`, `single_fault.csv`, `code/`
and `logs/`, and we tried to refute each claim with our own runs. Every script and output of ours is in
`studies/BB/pass72/review/`. We changed nothing outside that folder and this file.

## Verdicts

| claim | verdict | main evidence |
|---|---|---|
| 1. $d_{\rm eff}=4$, set by bracketed control flips, present in every pass of the family including the surface design | the class is confirmed everywhere, $d_{\rm eff}\le4$ is confirmed, $d_{\rm eff}=4$ as a lower bound is unverified | engine traces on 10 circuits, two production decoders, a rate-weighted count of the class |
| 2. half-cancelled catalyst errors need a check after every layer, otherwise two faults give $F=1/2$ | confirmed for the two cadences tested, the word "needs" is too strong | 114 of 280 forced shots accepted with $F=1/2$ on the old circuit, 0 of 280 on the final one |
| 3. the $5\times3$ catalyst fails because $\hat Z_L$ plus one control flip costs $d_Z^{\rm cat}+1=4$ | refuted | that set never fails on three circuits, the cheapest failing version costs $d_Z^{\rm cat}+2$ |
| 4. 0 wrong single faults, 6 failing random pairs, all bracketed, gaps $-28.7$ to $1.4$ dB | confirmed, with a wording fix | fault counts recomputed, every failing pair traced, 2.76 million resampled SD6 single-fault shots with 0 wrong |
| 5. production yields, $P$, volumes, yield set by the 19-qutrit catalyst, three quarters of the volume in factories | confirmed | every number recomputed from the chunk files, a single-fault yield census |
| 6. after rule b the first stage misses 1, 2 and 0 GARI failures | confirmed | recomputed from the stage files |

The surface design has the same weight-4 undetected logical. All four final circuits and the ladder circuits show it.
Its distance $d_X^{\rm cat}=3$ hides it, so the surface design's floor stays 3, and the class's own rate there is
about $3\,p^4$. The ladder report knows its two-fault and three-fault members under other names but misses the
four-fault member, so its floor formula needs a constant term 4, and its prediction that $t=5$ is reachable is wrong.

## What we ran

Most runs used `studies/R12R_rtcorr/engine/protosim_r12` in `trace` mode, where no noise is sampled and every detector,
record flip, $\lambda$ and the output state are printed. The rest put forced faults through a production decoder,
pass72's own through `code/force72.py`, or the LADDER's through `LADDER/exact/code` and its engine `protosim_x`.
Scripts:

1. `brk.py`. For each column qubit $c$ and gate it finds the layer ops of $c$ (fan-out and unfan with its copies, its
   own CC gates), the last noise location on $c$ before them ($X_1$, $X_3$) and the first after them ($X_2$,
   $X_4$), and traces subsets of $\{X_1,X_2,X_3,X_4\}$ over 16 seeds. It handles the SI1000 circuits, where a CNOT is
   compiled to $H\,{\rm CZ}\,H$ and the protocol's layer ticks are original ticks.
2. `zl_test.py`, `zl_dec.py`, `zl_p72.py`. A lightest $\hat Z_L$ of the catalyst right before gate 1, with and
   without control flips, in trace mode, through the LADDER production decoder and through pass72's own rule and
   GARI-NMS-8.
3. `brk_coef.py`. Every pair of X-type faults on $c$ in the windows before and after its layer, traced, to get the
   rate-weighted count of zero-syndrome single-layer flips and from it the coefficient of the four-fault class.
4. `census72.py`. The yield census $B=\sum_f (r_f/p)\Pr[f\text{ rejected}]$ of the LADDER report, from pass72's own
   exhaustive single-fault files, split by circuit part.
5. `verify_prod.py`. Yield, $P$, failures and first-stage misses recomputed from the production chunk files.
6. `trace_sets.py`, `halfcancel_check.py`, `stuck_col.py`, `stuck_o7.py`, `single_resample.py`. The failing random
   pairs, the half-cancelled class, the stuck-control class and a resampled single-fault test.

Outputs are the `out_*.txt` files next to the scripts. `pids.txt` lists every background process.

## Claim 1, bracketed control flips

### The class is real and generic

An X on column qubit $c$ just before its fan-out and another just after its unfan make that layer use the flipped
control. The copies take the flipped value and return to $|0\rangle$ at the unfan, so no flag fires, and no outer
check touches $c$ between the two faults. Doing this around the layer of $c$ in both gates flips the controls of both
gates. The catalyst returns with $\lambda=1$ and the output becomes $\bar X$ applied to the target state, with
$F=1/4$. We traced this on every column of ten circuits, as follows:

| circuit | columns | $X_1X_2$ or $X_3X_4$ alone | $X_1X_2X_3X_4$ | gate-1 bracket on column $r$, gate-2 bracket on column 3 |
|---|---|---|---|---|
| final SD6 $10^{-3}$, `R12R_rtcorr/pir/s8fP2I_0.001/s8frx` | 7 | $\lambda=2$, rejected | accepted, $\lambda=1$, 0 detectors, 0 flipped records, $F=1/4$ | same |
| final SD6 $5\times10^{-4}$, `R12R_rtcorr/pir/s8fP2IRA/s8frx` | 7 | $\lambda=2$ | same as above | same |
| final SI1000 $5\times10^{-4}$, `R12R_rtcorr/pir/s10qR25/s10qrx` | 7 | $\lambda=2$ | same | same |
| final SI1000 $10^{-3}$, `R11Y_yield/pir/s10qP2/s10qcrx` | 7 | $\lambda=2$ | same | same |
| LADDER o7c33 SD6 and SI1000, o7c53 SD6, $10^{-3}$ | 7 | $\lambda=2$ | same | same |
| pass72 SD6 and SI1000, $10^{-3}$ | 6 | $\lambda=2$ | same | same |

Every column passed with all 16 seeds. The real-time column corrections of the final circuits never fired, because
no outer round sees the error. The RC, PC, PIG0 and SF0 rules act on flags and detectors, and growth keeps a logical
of the $7\times7$ code, so none of them can catch a set with no detector and no flipped record. The current surface
design therefore has a weight-4 undetected logical class.

The two production decoders treat its subsets as follows. On o7c33 and o7c53 SD6 $10^{-3}$, with the LADDER
acceptance and decoder and 64 seeds per set (`out_zldec_*.txt`):

| set | faults | accepted and failing | score |
|---|---|---|---|
| $X_1X_2X_3X_4$, one column or two columns | 4 | 64 of 64, $1-F=0.75$ | 95.1 dB, the decoder's cap |
| $X_1X_2X_3$ | 3 | 64 of 64 | 55.2 dB |
| $X_2X_3X_4$ | 3 | 64 of 64 | 39.8 dB |
| $X_1X_2X_4$, $X_1X_3X_4$ | 3 | 0 | |
| $X_1X_4$ | 2 | 64 of 64 | 0.0 dB, a tie |
| $X_2X_3$ | 2 | 0 | |

pass72's GARI-NMS-8 gets the four-fault set wrong in 40 of 40 shots with no detection event (`out_zl_p72_SD6_0.001.txt`),
as `logs/exp_bracket.SD6.0.001.log` says.

### How large the class is

`brk_coef.py` sums $r_br_a/p^2$ over every pair of X-type faults on $c$, one in the window from the last check
interaction to the layer and one in the window from the layer to the next check interaction, that the engine shows
to be a zero-syndrome single-layer flip. Any gate-1 flip combines with any gate-2 flip, so
$A_4\approx S_1S_2$. The counts are lower bounds because faults on the copies are left out.

| circuit | $S_1$ | $S_2$ | $A_4$ | $A_4p^4$ at $10^{-3}$ |
|---|---|---|---|---|
| final SD6 $10^{-3}$ | 1.56 | 1.92 | 3.0 | $3.0\times10^{-12}$ |
| pass72 SD6 $10^{-3}$ | 43.7 | 52.6 | $2.3\times10^3$ | $2.3\times10^{-9}$ |

In the surface design the class is negligible next to its weight-3 floor, $A_3\ge289$ or $2.9\times10^{-7}$ per kept
attempt at $10^{-3}$. In pass72 it is 760 times larger. There a column qubit can idle for up to 15 ticks before or
after its layer with no check on it, against 1 to 5 ticks in the surface pass. Those windows also feed the two-fault
ties and the three-fault failures above.

### Whether 4 is also a lower bound

pass72 shows no failing single fault, and its pairs fail only as near ties, but nothing rules out a three-fault
score-blind set. `code/circdist72.py` searched the qubit-side mirror, not the circuit. The LADDER's stuck-control term
$2+d_X^{\rm cat}-g_X$ is the obvious candidate. Under SD6 each control drives 2 or 3 qutrits, $g_X=3$ and the term is
5. Under SI1000 the column qubit drives 7 qutrits that share 5 with one of the 42 lightest $\hat X_L$ supports of
$[[19,1,6]]_3$, so $g_X=5$ and the term is 3. We forced the matching set, an X on the column after its fan-out, an X
before its unfan and one completion fault on the sixth qutrit, which needs no flag silencer because the column has
no flag. The same construction on o7c33 fails in 7 and 17 of 1024 seeds at 95.1 dB, which reproduces the LADDER's
class 2 (`out_stuck_pre2_o7c33.txt`). On pass72 SI1000, 21 sets of 20,000 shots each were all rejected by the catalyst
rule (`out_stuckcol_*.txt`). So if the class exists there its acceptance is below about $10^{-4}$ per set. That is
far smaller than in the surface design but it does not prove $d_{\rm eff}=4$ for SI1000.

Verdict on claim 1. The class is confirmed in every pass we tested, including all four final surface designs.
$d_{\rm eff}\le4$ is confirmed. $d_{\rm eff}=4$ as a lower bound is unverified, and under SI1000 the LADDER formula
gives 3.

## What this means for the LADDER report

The class is partly known there under other names:

1. Its two-fault members are the "column-X pairs", $t=2$ at 0 to 2 dB, about 221 of $A_2=236$ for o7c33. The example
   in `exact/EXACT.md` is an X before the gate-1 fan-out plus a second X on the same column.
2. The decoder-model logical of weight 3 that `stimdist.py` found, two X around one layer plus the soft $\lambda$
   edge, is a single bracket with the $\lambda$ prior standing in for the second one.
3. One of the six failures at $u\ge2$ in section 9 of `EXACT.md`, the "column-X triple" at 58.6 dB, is a three-fault
   member.

The four-fault member with no detector is new. The LADDER never ran it, and its floor formula has no term for it.
Its $\hat Z_L$ term is also not the cheapest. The cheapest failing $\hat Z_L$ set is a $\hat Z_L$ before gate 1 plus a
zero-syndrome flip of gate 2, which costs $d_Z^{\rm cat}+2$, not $2d_Z^{\rm cat}$ (claim 3 below). The corrected
floor reads
$$t_{\rm floor}=\min\bigl(d_X^{\rm cat},\ 2+d_X^{\rm cat}-g_X,\ c,\ d_Z^{\rm cat}+2,\ 4,\ d_{\rm out}\bigr),$$
where the 4 is two single-layer flips at two faults each. It changes only if some check reads the column qubit during
its own layer, for example through one of its copies, as pass72's open problem 1 suggests.

Consequences, as follows:

1. No number the LADDER measured changes. Every simulated point has $t_{\rm floor}\le3$, and the four-fault class adds
   only about $3\,p^4$ in the surface pass.
2. The rule "a floor of $t$ needs every term to reach $t$" now caps $t$ at 4 for this family. Section 7's claim that
   $t=5$ is reachable with the $9\times9$ outer code, the 5-group $5\times3$ catalyst and $c\ge5$ is wrong. The cheapest
   $t=4$ point it names, o7c53 with `cat_end='z'`, still has $t=4$, with the bracketed class as one of its floor
   classes.
3. The three-fault members score 1.3 to 1.8 fault units at $10^{-3}$. They belong in the $u\ge2$ accounting next to
   class 1 and N1, which the triple enumeration of `EXACT.md` did not include.

## Claim 2, half-cancelled catalyst errors

We forced an X on catalyst qutrit $j$ right before its first gate-2 CC and $X^{-1}$ right after its last gate-2 CC,
for 7 qutrits and 40 shots each, through pass72's rule and decoder (`out_halfcancel_*.txt`). On the earlier circuit
with one doubled check point per gate, 114 of 280 shots were accepted, all with $F=1/2$. On the final circuit with a
check after every layer, none of 280 were accepted. The mechanism is the LADDER's N1 and catalyst-transient class:
catalyst readouts measure the parity of the column bits and the rule keeps one parity. Its weight is the LADDER's
term $c$.

Verdict on claim 2. Confirmed for the two cadences tested. "Needs a check after every layer" goes too far. pass72's
own screening table puts the class at 5 faults for a doubled check after every second layer, above
$d_{\rm eff}=4$, at a yield cost about 1,000 lower in $B$. We did not test that variant.

## Claim 3, the reason the $5\times3$ catalyst was rejected

A $\hat Z_L$ before gate 1 alone gives $\lambda\ne1$ everywhere. The results with flips are as follows:

| set | o7c33 and o7c53, LADDER decoder, 64 seeds | pass72 SD6 $10^{-3}$, $\hat Z_L$ of weight 6, GARI, 40 shots |
|---|---|---|
| $\hat Z_L$ + $X_2$ that stays, the claimed $d_Z^{\rm cat}+1$ set | no accepted failure in 64 seeds | accepted, decoded right in 40 of 40, 3 detection events |
| $\hat Z_L$ + gate-2 bracket $X_3X_4$, $d_Z^{\rm cat}+2$ faults | fails in 64 of 64 at 95.1 dB | fails in 40 of 40, no detection event, $F=1/4$ |
| $\hat Z_L$ + gate-1 bracket $X_1X_2$ | accepted, $F=1$ in trace mode | accepted, $F=1$ |
| the other power $\hat Z_L^2$ with any of these | $\lambda=0$, rejected | $\lambda=0$, rejected |

The single persisting X leaves a data error that the outer checks see, and neither decoder fails on it. The failing set needs a zero-syndrome
gate-2 flip, so it costs $d_Z^{\rm cat}+2$, which is 5 for the $5\times3$ catalyst. That is above the bracketed cap of
4. The trace runs of `zl_test.py` show the same pattern on the final SD6 circuit.

Verdict on claim 3. Refuted. The $5\times3$ catalyst would have kept $d_{\rm eff}=4$, as long as $c\ge4$ and its
control groups give $g_X\le3$.

## Claim 4, single faults and pairs

The fault counts are right. Summing the Paulis of every channel over the PIR's 35,000 and 75,343 locations gives
921,256 and 1,168,390, the counts of `single_fault.csv`. One weakness: `code/single72.py` ran the engine's `single`
mode with `samples=1`, so every fault saw one draw of the random ideal outcomes. The LADDER census used 8 draws. A
fault that fails only for some outcomes can slip through one draw. We reran SD6 $10^{-3}$ with three new draws per
fault through the same rule and decoder, split over three processes (`out_single_resample_SD6_0.001*.txt`). That is
2,763,768 shots, exactly three per fault. None was a bad strict acceptance and none of the 192,924 decoded shots was
wrong. The decoded count is exactly three times pass72's 64,308, so the verdict of each single fault does not depend
on the outcome draw here. We did not repeat this under SI1000.

The pair claim needs a wording fix. The "6 of $2\times20{,}000$" are 6 failing shots from 3 distinct pairs under SD6,
and 4 shots from 2 pairs under SI1000. We traced all five (`out_pairs_*.txt`). Two, both SD6, are two X on one
column qubit between its two layers, the $X_2X_3$ shape, which ties with the $X_1X_4$ partner. The other three use two
columns. Each fault leaves a persisting X that flips one or both gates of its column, and the partner set differs from
the pair by the two-column bracketed logical. One of them has a Z on column qubit 7 inside the $H$ sandwich of an
outer X check, which acts as an X afterwards. Alone that Z gives $\lambda=2$, so it is a control flip too. All five
belong to the bracketed class and their gaps are $-28.7$ to $1.4$ dB, as claimed. The sample draws 20,000 pairs,
while the 3,233 nearby locations alone form about $5\times10^6$ location pairs before Paulis are counted. So the test
shows the class but says little about $d_{\rm eff}$.

Verdict on claim 4. Confirmed, with the wording fix. The single-draw weakness does not change the SD6 result.

## Claim 5, production numbers and where the yield goes

Our recomputation from the chunk files (`out_verify_prod.txt`) matches `results.csv` exactly:

| point | attempts | accepted | yield | $P$ at the loosest cut | failures | $1-F$ of the failures |
|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 200,000 | 36,175 | 0.1809 | $4.91\times10^{-4}$ | 20 | 0.75, 1 |
| SD6 $10^{-3}$ | 200,000 | 6,600 | 0.0330 | $4.24\times10^{-3}$ | 32 | 0.25, 0.75, 1 |
| SI1000 $5\times10^{-4}$ | 200,000 | 23,328 | 0.1166 | $3.64\times10^{-4}$ | 9 | 0.75, 1 |
| SI1000 $10^{-3}$ | 200,000 | 2,509 | 0.0125 | $2.39\times10^{-3}$ | 7 | 0.75, 1 |

No production failure has $F=1/2$, so the half-cancelled class does not show. The largest full forced gap of any
failure is 20.6 dB. The volume split from `code/vol72.py` puts 0.74, 0.80, 0.71 and 0.79 of the volume per attempt in
the factories, so "three quarters" holds.

The single-fault census (`out_census72.txt`) gives $B=3424$ under SD6 and $4134$ under SI1000. Then
$e^{-Bp}$ predicts 0.1805 and 0.0326 under SD6, within 1% of the measured yields, so the SD6 pair term is zero within
errors. Under SI1000 it predicts 0.127 and 0.016 against 0.117 and 0.0125, a pair term
$C\approx(2.4\text{ to }3.3)\times10^5$, ten times the LADDER's SI1000 values. The split of $B$, SD6 first, is as
follows:

| part | $B$, SD6 | share | $B$, SI1000 | share |
|---|---|---|---|---|
| catalyst data qutrits | 1344 | 39% | 1225 | 30% |
| Steane factories | 840 | 25% | 1626 | 39% |
| TSUM gates between catalyst data and ancilla blocks | 460 | 13% | 460 | 11% |
| CC gates | 222 | 6% | 222 | 5% |
| copies and flags | 352 | 10% | 378 | 9% |
| column qubits | 187 | 5% | 165 | 4% |
| outer and catalyst ancillas | 19 | 1% | 58 | 1% |

The catalyst and its Steane machinery carry 84% of $B$ under SD6 and 86% under SI1000. By rejection reason, the
catalyst rule takes 80% and 84% of $B$, the post-selected detectors 14% and 13%, and $\lambda$ 6% and 4%. The outer
data qubits cost nothing, since every outer fault is decoded. For comparison the LADDER's o7c33 has $B=891$.

Verdict on claim 5. Confirmed.

## Claim 6, first-stage misses

From the stage files, rule a leaves 1, 3 and 1 GARI failures unflagged at SD6 $5\times10^{-4}$, SD6 $10^{-3}$ and
SI1000 $5\times10^{-4}$, and rule b leaves 1, 2 and 0. The full gaps of the rule-b misses are 0.2 dB, and 2.4 and
15.2 dB. The stage is off at SI1000 $10^{-3}$.

Verdict on claim 6. Confirmed.

## Is the poor yield fundamental to a BB outer code

No. The parts tied to the outer code, the column qubits, their copies and the outer ancillas, are 16% of $B$ under
SD6 and 14% under SI1000. The outer code also stretches the catalyst's life through its 8-tick rounds, which sits
inside the catalyst share. The rest comes from three choices, as follows:

1. a 19-qutrit catalyst,
2. Steane error correction fed by factories,
3. a check after every layer.

We estimate that a BB pass with the surface pass's own $3\times3$ catalyst and cadence would sit near $B\approx900$ to
$1100$, a yield of about 0.6 at $5\times10^{-4}$, with $d_{\rm eff}=3$ like the surface design.

What is fundamental is the price of $d_{\rm eff}=4$. It needs $d_X^{\rm cat}\ge4$, and the LADDER puts a 15-qutrit
catalyst at about 660 more in $B$ than the $3\times3$. Since the bracketed class caps every design of this family at 4,
nothing is gained by going past $d_X^{\rm cat}=5$.

## Fixes, ranked

The estimates use $Y=e^{-Bp}$ with the census split above and pass72's own screening table. The SI1000 yields would
sit lower by the pair term.

1. Replace $[[19,1,6]]_3$ and its factories by the $5\times3$ qutrit surface catalyst with its own ancillas, with
   control groups of at most 3 qutrits so that $g_X\le3$, and at least 4 catalyst Z readouts in gate 2. Claim 3's
   objection does not hold, and $d_{\rm eff}$ stays 4. Removing the factories and the TSUM blocks, scaling the data and
   CC terms by 15/19 and adding the LADDER's o7c53 ancilla cost scaled to this cadence gives $B\approx2100$. Then $Y$
   is about 0.35 at $5\times10^{-4}$ and 0.12 at $10^{-3}$ under SD6, against 0.18 and 0.033. The volume per attempt
   also falls by about three quarters, to near 2,500 qudit-rounds.
2. If the catalyst stays, check it with a doubled round after every second layer instead of every layer. pass72's
   screening at three controls gives $\Delta B=-1100\pm80$ at $5\times10^{-4}$ and $-970\pm100$ at $10^{-3}$, and the
   half-cancelled class stays at 5. With $B\approx2400$, $Y$ is about 0.30 and 0.09. This is one knob and needs only
   the window test rerun.
3. Drop the outer round in the middle of each gate. The screening gives $\Delta B=-570\pm70$ at $5\times10^{-4}$ and
   $-380\pm90$ at $10^{-3}$. It doubled the loosest-cut failures in pass72's decoding check, but those have low gaps
   and a cut removes them. Together with fix 1 this gives $B\approx1600$ to $1750$, and $Y$ about 0.43 and 0.18.

Fixes 1 and 2 overlap, since fix 1 sets a new cadence too. All three numbers are estimates from the census split and
6,000-attempt screening runs, good to perhaps 20% in $B$, and each needs its own census and class checks before use.

Two more points, as follows:

1. Neither the $\lambda$ prior nor the column order is a yield lever. The column qubits are 5% of $B$. A smaller $q$
   would not help fidelity either. The three-fault bracketed set $X_2X_3X_4$ scores 39.8 dB with the LADDER decoder,
   which is the weight of the soft $\lambda$ edge at $q=9\times10^{-5}$, 40.5 dB. With $q\to0$ we expect the decoder to
   make the same mistake at about two fault units, so the failure would pass more cuts. We did not run this.
2. The schedule matters for fidelity. pass72's columns idle up to 15 ticks unchecked next to their layers, which
   makes the bracketed class 760 times more likely than in the surface pass. Running each column's layer right
   after an outer Z round on its checks, and measuring them again right after, would bring $A_4$ back near the
   surface value.

## Smaller points

1. `protocol.json` of every final circuit carries `deff: 5`. $d_X^{\rm cat}=3$ makes it 3, and the bracketed class
   would cap it at 4 anyway.
2. The LADDER's `minimize.evaluate` and pass72's `Forcer.run`, which our scripts call, delete their own temporary
   files after each call. Those files were written by us under `review/tmp`. Nothing else was removed.
3. We stopped our own glaser resample process, PIDs 2958011 and 2958013, once the hertz workers covered the rest of
   the locations, before it started an SI1000 rerun. `pids.txt` records it.

## Files

Under `studies/BB/pass72/review/`: the scripts named above, `run_*.sh` launchers, `pids.txt`, and these outputs:
`out_brk_*.txt` for the bracket traces, `out_zl_*.txt` and `out_zldec_*.txt` for the $\hat Z_L$ sets,
`out_coef_*.txt` for $A_4$, `out_census72.txt`, `out_verify_prod.txt`, `out_pairs_*.txt`, `out_halfcancel_*.txt`,
`out_stuck*.txt` and `out_single_resample_*.txt`.
