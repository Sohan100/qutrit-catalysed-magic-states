# A rule for how the code knobs move fidelity and yield (Oct 25 2026)

**Correction, Oct 27 2026.** The review of the native BB pass (`studies/BB/pass72/REVIEW.md`) found a four-fault class
this report missed. An X on a column qubit just before its layer and another just after flip that layer's control with
no detector. Doing this in both gates gives an accepted wrong output with $\lambda=1$ and $F=1/4$. Every design here
has it. The review also found that the cheapest failing $\hat Z_L$ set costs $d_Z^{\rm cat}+2$ faults, not
$2d_Z^{\rm cat}$. The floor therefore reads
$$t_{\rm floor}=\min\bigl(d_X^{\rm cat},\ 2+d_X^{\rm cat}-g_X,\ c,\ d_Z^{\rm cat}+2,\ 4,\ d_{\rm out}\bigr).$$
No measured number below changes, since every simulated point has a floor of 3 or less. The prediction in section 7
that $t=5$ is reachable is wrong. o7c53 with `cat_end='z'` still has $t=4$. Section 8, item 5, has the details.

## Summary

Sohan asked for a protocol whose code parameters we can change, with a clear way to tell whether a change raises or
lowers the magic-state fidelity and the yield, the way a larger $d_1$ lowers both $P$ and $Y$ in cultivation. We found
such a rule for our catalysed pass. It has a yield part and a fidelity part. We checked both against exact fault
enumeration, two independent reviews and direct simulation of a ladder of design points under SD6 and SI1000.

**Yield.** The kept fraction with no extra cut follows
$$Y_{\max}=\exp\bigl(-Bp-Cp^2\bigr),\qquad B=\sum_f\frac{r_f}{p}\,\Pr[f\text{ alone is rejected}],$$
where $f$ runs over the single faults of the circuit with rate $r_f$. A census of single faults gives $B$ exactly in
minutes. $B$ adds over the parts of the circuit, so every knob has a fixed yield price. $C$ is a smaller pair term.

**Fidelity.** Per kept attempt, at a cut of $u$ fault units on the decoder's score,
$$P(u)\approx\sum_c A_c\,p^{t_c}\,\rho_c(u),$$
summed over failure classes $c$. Here $t_c$ is the number of faults in the class, $A_c$ the rate-weighted count of its
cheapest fault sets, and $\rho_c(u)$ the share of them that pass the cut. The slope of $P$ against $p$ is the smallest
$t_c$ among the classes that survive the cut. With a strict cut it reaches the floor
$$t_{\rm floor}=\min\Bigl(d_X^{\rm cat},\ 2+d_X^{\rm cat}-g_X,\ c,\ 2d_Z^{\rm cat},\ d_{\rm out}\Bigr).$$
$g_X$ is the largest number of qutrits that one control group shares with a lightest $\hat X_L$, and $c$ is the number
of catalyst Z-check readouts during gate 2. At a moderate cut the outer code adds the term
$\lceil (d_{\rm out}+u)/2\rceil$, which dominates in our range of $p$ whenever it is smaller than the floor's coefficient
allows.

**The rule for a knob change.** A change lowers $P$ at the operating point only if it raises the exponent of the class
that dominates there or lowers its coefficient. It lowers $Y$ by $e^{-\Delta B\,p}$, which the census gives exactly.
Raising a knob whose term is not the smallest buys no fidelity and still costs yield. A floor of $t$ needs every term to
reach $t$: $d_X^{\rm cat}\ge t$, $g_X\le d_X^{\rm cat}+2-t$, $c\ge t$, $d_Z^{\rm cat}\ge t/2$ and $d_{\rm out}\ge t$.

**What the ladder shows.** The steps are as follows:

1. Outer code $5\times5\to7\times7$ with the $3\times3$ catalyst. At a cut of one fault unit the exponent rises from
   2.62 to 3.85 and $P$ at $10^{-3}$ falls 4.0 times, for $\Delta B=256$. This is our analogue of cultivation's
   $d_1=3\to5$. In our own exact-T cultivation data that step changes the exponent from 2.66 to 2.46 at the same cut,
   lowers $P$ through the prefactor, and raises $B$ from about 620 to 2965.
2. Outer code $7\times7\to9\times9$. No gain at $10^{-3}$, $1.90\times10^{-5}$ against $1.98\times10^{-5}$. The
   catalyst classes take over, while $B$ grows by 130.
3. Catalyst $3\times3\to5\times3$, in 3 or 5 control groups. No gain. $c=3$ caps the floor at 3 and the outer term
   still dominates at $u=1$, while $B$ grows by 660 to 810.
4. One more catalyst readout after gate 2 on the $5\times5$ point, $c=2\to3$. The rule predicts that the weight-2
   score-blind class N1 goes away. At equal kept share and $u\ge2$, o5c33 has 31 failures, 27 of them with $F=1/2$,
   and o5c33_ce has 3, none with $F=1/2$, under SD6 (conditional probability $1.2\times10^{-5}$, $2.4\times10^{-7}$
   for $F=1/2$ alone). Under SI1000 it is 31 against 2 ($3.1\times10^{-6}$). The yield cost is $\Delta B=57$, as the
   census says.

Our first hypothesis left out the readout term $c$. It predicted that a $d_X^{\rm cat}=5$ catalyst lifts the floor to 4
or 5. The exact enumeration found the class that breaks this, an independent verifier confirmed it, and item 4 tests
the corrected rule.

## 1. What we did

We took the current pass, s8f under SD6 and s10q under SI1000, and changed only the code knobs. Every other knob is
the final circuits'. We left out the add-ons PC, PI, RC, PIG0 and SF0, the C stage and growth, so every rung is built
by the same rule and the classes stay readable. We call this the plain pass. Then we did the following, as follows:

1. A census of every single fault of every point, which gives $B$ exactly and shows that no single fault is kept and
   fails.
2. A search for the minimum-weight failing fault sets of the $7\times7$, $3\times3$ point, and constructions of the
   cheapest set of each class for every other point.
3. Direct simulation from $10^{-4}$ to $10^{-2}$, 1 to 10 million attempts per point and value of $p$ where it
   matters, scored by COMMON.md: exact $F$ from the engine, a failure is $1-F>10^{-6}$, 90% Poisson limits, no
   extrapolation.
4. Three independent reviews: the yield claims, the fits and statistics, and the fault distances. Section 8 lists what
   they changed.

## 2. Knobs and what protosim builds today

`code/build_ladder.py` calls the final designs' builders (`R8S_sd6/code/build8.py` for SD6,
`R10A_si1000g/code/build10.py` for SI1000) with the knobs of `R12R pir/s8fP2IRA` and `R11Y pir/s10qP2`. The knobs and
what the builder supports are as follows:

| knob | builder setting | what the builder supports today |
|---|---|---|
| outer code | `outer` | `surface:RxC` of any size, `shor49`, `bb42`, `bb42m`. The engine allows at most 16 branch bits, so $w\le16$, and its time grows as $2^w$ |
| catalyst | `catalyst` | `qsurf:dX:dZ` with $n_2\le32$ data and at most 31 checks (3x3, 5x3, 3x5, 5x5, 7x3 have lookup tables), and the Steane-type `colour7_steane`, `golay_steane`, `qr19_steane` |
| control groups | `control=seq:m`, groups | $m\ge3$. `build_ladder.py --groups` passes a partition, `code/groups.py` finds the one with the smallest $g_X$ |
| catalyst checks | `cat_every`, `cat_end`, `cat_anc_sets`, `cat_prep_cycles` | any. `cat_end` adds one Z-only or full cycle after the last layer |
| outer rounds | `outer_ec` (`zevery`, `fmid`, `zmid`), `prep_rounds`, `final_rounds` | any |
| copies and flags | `strip`, `npool`, `copy_flags`, `flag_ps` | as in the final designs |
| growth | `STACK_GROWTH_D` in the growth stage | written for the $7\times7$ pass into $D=11$ or 15. Not run here |
| cut | score $g=\min(g_X,g_Z)$ | any. We use fault units $u=g/(10\log_{10}(1/p))$ |

The design points, all with a rotated surface outer code and a qutrit surface-code catalyst, are as follows:

| point | outer | $w$ | catalyst | $n_2$ | $d_X^{\rm cat}$, $d_Z^{\rm cat}$ | groups | $g_X$ | $c$ | $t_{\rm floor}$ | outer term at $u=1$ |
|---|---|---|---|---|---|---|---|---|---|---|
| o5c33 | $5\times5$ | 5 | $3\times3$ | 9 | 3, 3 | 3 | 2 | 2 | 2 | 3 |
| o5c33_ce | $5\times5$ | 5 | $3\times3$ | 9 | 3, 3 | 3 | 2 | 3 | 3 | 3 |
| o7c33 | $7\times7$ | 7 | $3\times3$ | 9 | 3, 3 | 3 | 2 | 3 | 3 | 4 |
| o9c33 | $9\times9$ | 9 | $3\times3$ | 9 | 3, 3 | 3 | 2 | 3 | 3 | 5 |
| o7c35 | $7\times7$ | 7 | $3\times5$ | 15 | 3, 5 | 3 | 2 | 3 | 3 | 4 |
| o7c53 | $7\times7$ | 7 | $5\times3$ | 15 | 5, 3 | 3 | 3 | 3 | 3 | 4 |
| o7c53_g5 | $7\times7$ | 7 | $5\times3$ | 15 | 5, 3 | 5 | 2 | 3 | 3 | 4 |

o5c33_ce is o5c33 with `cat_end='z'`. Every 3-group partition of the $3\times3$ catalyst has $g_X=2$, and the best
3-group partition of the $5\times3$ catalyst has $g_X=3$, both by exhaustive search. A 5-group partition with $g_X=2$
exists. Every circuit passes the engine's `zero` mode under both noise models.

## 3. Yield

### 3.1 Why $Y=e^{-Bp}$

In our circuits a single fault $f$ is rejected either always or never, which the census checks over 8 samples of the
random ideal outcomes. At low $p$ an attempt is kept iff none of its rejecting faults fires, and faults fire
independently, so
$$Y=\prod_f\bigl(1-r_fR_f\bigr)\bigl(1+O(p^2)\bigr)=e^{-Bp+O(p^2)},\qquad B=\sum_f\frac{r_f}{p}R_f .$$
The $p^2$ term counts pairs that are rejected together although each fault alone is kept, minus pairs where one fault
cancels the other's rejection.

### 3.2 $B$ of every point

| point | $B$, SD6 | $B$, SI1000 | catalyst data | catalyst ancillas | CC gates | copies and flags | column | outer ancillas |
|---|---|---|---|---|---|---|---|---|
| o5c33 | 635.1 | 639.9 | 342.4 | 99.7 | 85.4 | 75.0 | 27.9 | 4.7 |
| o5c33_ce | 692.5 | 681.2 | | | | | | |
| o7c33 | 891.0 | 872.0 | 488.8 | 120.7 | 121.4 | 105.0 | 46.9 | 8.3 |
| o9c33 | 1020.6 | 998.5 | 536.1 | 120.7 | 154.3 | 135.0 | 61.2 | 13.4 |
| o7c35 | 1551.6 | 1376.9 | 972.2 | 217.0 | 202.3 | 105.0 | 46.9 | 8.3 |
| o7c53 | 1552.7 | 1389.8 | 972.9 | 217.4 | 202.3 | 105.0 | 46.9 | 8.3 |
| o7c53_g5 | 1698.3 | 1592.2 | 942.9 | 217.4 | 202.3 | 259.9 | 66.5 | 9.3 |

The split columns are SD6. What the census shows is as follows:

1. Outer data cost no yield. An outer fault is decoded, never rejected. The outer code raises $B$ only through the
   $2w$ layers the catalyst waits through: $+256$ from $w=5$ to 7 and $+130$ from 7 to 9.
2. The catalyst carries about half of $B$. A 15-qutrit catalyst adds about 660 over the $3\times3$, and $3\times5$
   and $5\times3$ cost the same to 0.1%.
3. Five control groups instead of three add about 150, almost all in copies and flags.
4. One extra catalyst cycle at the end adds 57 under SD6 and 41 under SI1000.
5. The catalyst pass rule gives 53 to 69% of $B$, aborts on PS detectors 21 to 39%, the final catalyst syndrome 2 to
   8% and $\lambda$ 2 to 9%.

### 3.3 Checks and the pair term

The yield reviewer recomputed $B$ by direct sampling at $p=10^{-5}$, 25 million attempts each: $890.2\pm3.0$ for o7c33
SD6, $1697.6\pm5.9$ for o7c53_g5 SD6 and $875.7\pm3.0$ for o7c33 SI1000, all within 1.3 standard errors of the census.
At $p=2\times10^{-4}$ every SD6 point's $Y_{\max}$ sits within 0.1% of $e^{-Bp}$.

Above that we need the pair term. With $B$ fixed at the census value, a fit over $5\times10^{-4}\le p\le2\times10^{-3}$
gives the following. "Constant" fits one $C$, whose error we scale by $\sqrt{\chi^2/{\rm ndf}}$ where that exceeds 1.
Where its $\chi^2$ is large the misfit is a trend, so we also give $C$ with a $p^3$ term.

SD6:

| point | census $B$ | $C$, constant | $\chi^2$/ndf | $C$ with a $p^3$ term | $Y_{\max}$ at $10^{-3}$, measured | $e^{-Bp-Cp^2}$ | $e^{-Bp}$ |
|---|---|---|---|---|---|---|---|
| o5c33 | 635.1 | $2924\pm149$ | 0.9/2 | $3334\pm660$ | 0.5282 | 0.5284 | 0.5299 |
| o5c33_ce | 692.5 | $2890\pm164$ | 1.5/2 | $2450\pm809$ | 0.4991 | 0.4989 | 0.5003 |
| o7c33 | 891.0 | $9412\pm454$ | 9.7/2 | $11752\pm833$ | 0.4061 | 0.4064 | 0.4102 |
| o9c33 | 1020.6 | $16046\pm2166$ | 44.5/2 | $23686\pm1240$ | 0.3537 | 0.3546 | 0.3604 |
| o7c35 | 1551.6 | $13730\pm1231$ | 4.9/2 | $16778\pm1715$ | 0.2092 | 0.2090 | 0.2119 |
| o7c53 | 1552.7 | $11802\pm666$ | 4.6/2 | $14299\pm1651$ | 0.2095 | 0.2092 | 0.2117 |
| o7c53_g5 | 1698.3 | $10588\pm1133$ | 10.0/2 | $16006\pm1796$ | 0.1805 | 0.1811 | 0.1830 |

SI1000:

| point | census $B$ | $C$, constant | $\chi^2$/ndf | $C$ with a $p^3$ term | $Y_{\max}$ at $10^{-3}$, measured | $e^{-Bp-Cp^2}$ | $e^{-Bp}$ |
|---|---|---|---|---|---|---|---|
| o5c33 | 639.9 | $6929\pm231$ | 3.8/2 | $8511\pm845$ | 0.5233 | 0.5237 | 0.5273 |
| o5c33_ce | 681.2 | $7795\pm199$ | 0.7/1 | | 0.5019 | 0.5021 | 0.5060 |
| o7c33 | 872.0 | $14253\pm344$ | 4.6/2 | $16225\pm1060$ | 0.4118 | 0.4122 | 0.4181 |
| o9c33 | 998.5 | $18798\pm1439$ | 12.3/2 | $26723\pm2331$ | 0.3603 | 0.3616 | 0.3684 |
| o7c35 | 1376.9 | $20637\pm848$ | 2.0/2 | $23362\pm3030$ | 0.2467 | 0.2472 | 0.2524 |
| o7c53 | 1389.8 | $20096\pm1512$ | 6.2/2 | $27045\pm3056$ | 0.2437 | 0.2442 | 0.2491 |
| o7c53_g5 | 1592.2 | $20008\pm1500$ | 4.2/2 | $25713\pm3462$ | 0.1992 | 0.1994 | 0.2035 |

$C$ moves by about 650 for every unit of $B$, so it is only as good as $B$, which here is exact.

Sampling exactly two faults per attempt gives the true $p^2$ coefficient: 3.4k, 13.6k and 21.2k for o5c33, o7c33 and
o9c33 under SD6. The fits with a $p^3$ term agree with them within about 2 standard errors. Most of the pair term comes
from two X faults on or next to a column qubit between the gates. The real-time column correction fixes one, two make
it misfire, and $\lambda$ rejects. Under SI1000 pairs of tolerated catalyst deviations on one check add about as much
again. In practice $e^{-Bp}$ alone is good to 1% up to $5\times10^{-4}$ and to 4% at $2\times10^{-3}$.

Cultivation follows the same law in our exact-T data. $-\ln Y_{\max}/p$ runs from 621 to 614 for $d_1=3$ and from
2969 to 2942 for $d_1=5$ under SD6 between $10^{-4}$ and $3\times10^{-3}$, and from 656 to 649 and 3361 to 3329 under
SI1000.

## 4. Infidelity

### 4.1 The failure classes

The census shows that no single fault is kept and fails, at any point and under either noise model, over 4.5 million
kept single-fault shots. So every class needs at least two faults. The classes we found are as follows:

1. Column-X pairs, $t=2$. Two X faults on column qubits or their copies that the X-sector decoder cannot tell from the
   other class. Its model has circuit distance 3 through the soft $\lambda$ edge, so these attempts score 0 to 11 dB.
   They are most of $P$ with no cut, and a cut of a fraction of a fault unit removes them.
2. Catalyst readout classes. An X-type error on a catalyst data qutrit is read by every later catalyst Z-check readout
   of its check. Each CC layer it rides through flips its sign in the branch where that column bit is 1, so the
   readouts record the parity of the column bits of the layers since the error. The time-like tolerant rule `tl2s`
   forgives one deviation per check, so if $r$ readouts see the error, $r-1$ masking faults on that check's records
   hide it. The weight is $t=r$. Two cases matter, as follows:
   1. N1. The error is made just before gate 2, so it sees all $c$ readouts of gate 2, and the last one records the
      full column parity, which is $\bar Z$. The kept attempt ends in a $\bar Z$ eigenstate, $F=1/2$, and when the last
      readout is the one left firing the outer code sees nothing. $t=c$ with
      $c=\lceil w/\text{cat\_every}\rceil$, plus 1 with `cat_end`.
   2. N2. The error is made later and covers $m<w$ layers. The decoder completes the partial parity to $\bar Z$ with a
      gap of about $2m-w$ column weights. In our schedules $t=2$ and the score is about 16 dB for $w=7$ and 40 to 50 dB
      for $w=9$ at $10^{-3}$.
   The same mechanism works for a Z-type catalyst error, whose readouts are the X checks. One of the six high-score
   failures of o7c33 is such a set.
3. Catalyst $\hat X_L$, $t=d_X^{\rm cat}$. After gate 1 the catalyst holds $\hat C_L^{\pi}|\omega\rangle_L$, with $\pi$
   the column parity. An $\hat X_L^{e}$ there multiplies the branch by $\omega^{2e(-1)^{\pi}}$, so the output becomes
   $|\bar0\rangle+\omega^{2+e}|\bar1\rangle$ with $F=1/4$, $\lambda$ stays 1 and the outer syndrome does not change.
   Made between layers $r$ and $r+1$ of gate 1 instead, the same error acts on the outer code as
   $-\tfrac12 I-\tfrac{\sqrt3}{2}iZ_{1..r}$, which the decoder corrects for $r<w/2$ and completes to $\bar Z$, $F=0$,
   for $r>w/2$ with a gap of $2r-w$ column weights. Gate 2 behaves the same way. The cheapest sets have their
   $d_X^{\rm cat}$ faults inside one catalyst check window, and they may carry Z parts that cancel on a check.
4. Stuck control, $t=2+d_X^{\rm cat}-g_X$. An X on a copy before its layer gives its group $B$ the relative error
   $\hat C_B$, whose expansion $\hat C=\tfrac13\sum_{a,b}\omega^{2ab}\hat X^a\hat Z^b$ holds every Pauli on $B$. One
   more fault silences the copy's flag, and $d_X^{\rm cat}-g_X$ catalyst faults complete an $\hat X_L$ component. A
   factor of about $1/81$ from the coset outcome keeps it small. With flagged attempts kept, as SF0 does, the flag fault
   is not needed and $t=1+d_X^{\rm cat}-g_X$, which is 2 for the $3\times3$ catalyst. That is why SF0 caps the score of
   flagged attempts.
5. Two catalyst $\hat Z_L$, one before and one after the shift, $t=2d_Z^{\rm cat}$. One $\hat Z_L$ alone moves the
   catalyst's $\hat X_L$ eigenvalue and $\lambda$ rejects it.
6. The outer code, $t=\lceil (d_{\rm out}+u)/2\rceil$ at a cut of $u$ units and $d_{\rm out}$ for a strict cut. The
   stim mirror of o7c33 has circuit distance 7 in the Z sector.

### 4.2 What sets the coefficients

The coefficients move with the knobs as follows:

1. The $\hat X_L$ class grows with the number of lightest $\hat X_L$ supports and with the cube of the windows around
   the end of gate 1 and the start of gate 2 where a completed $\hat X_L$ leaves no outer trace. For o7c33 only 19 of
   its 136 score-blind units come from errors strictly between the gates.
2. N1 grows with the number of boundary catalyst qutrits and the window before gate 2, times $2^{-(c-1)}$ for the
   signs of the masks.
3. The outer term grows with the outer code's size and with the catalyst transients, so a larger catalyst raises it.
   At $u=1$ and $10^{-3}$ the $7\times7$ points with a 15-qutrit catalyst have 1.9 to 3.0 times the $P$ of o7c33.

### 4.3 Growth

Growth into the $D\times D$ code at the end adds failure sets but cannot raise the exponent. Until the new region is
stabilised the state sits in the $d_{\rm out}$ code, so growth classes need at least $\lceil (d_{\rm out}+u)/2\rceil$
faults. R8G found that the joint pass and growth gap stops near 114 dB and that growth family J sets up to 79% of $P$
at the highest cuts. So growth adds to the outer coefficient and leaves $t^*$ alone as long as $D\ge d_{\rm out}$. We
did not simulate growth for the ladder.

## 5. Exact checks

What the census, the enumeration and the verifier establish is as follows:

1. Every point, both noise models: no single fault is kept and fails, so $t\ge2$. This is exact, over every location
   and Pauli with 8 samples of the random outcomes, and the yield reviewer rechecked a sample.
2. o7c33 SD6, pairs. 1.31 billion pairs reduce by proved rules to 7.2 million that need the engine. Pairs with a
   linear member are exact, and the 7.2 million are importance sampled. $A_2=236\pm8$ per $p^2$, mostly column-X
   pairs. The verifier sampled exactly two faults over all locations, 4 million shots, and found $A_2=258\,[194,330]$
   with the highest failing pair at 21.8 dB, so $A_2(\ge45\ {\rm dB})<12.5$. It found no unsafe step in the reduction.
3. o7c33 SD6, triples. The score-blind floor is at least $A_3=289$ per $p^3$: the $\hat X_L$ class with any Z parts
   275, N1 13.7, stuck control 0.7. That is $2.9\times10^{-7}$ per kept attempt at $10^{-3}$. The $\hat X_L$ class over
   all scores is about 1190, and 559 of it scores at least 60 dB.
4. o7c33 SD6, the data at $u\ge2$. Six failures over $5\times10^{-4}$ to $3\times10^{-3}$. Each was replayed and reduced
   to a minimal set: two are the $\hat X_L$ class, one is a Z-type readout class, one a column-X triple, all of weight
   3, and two at $2\times10^{-3}$ are outer-code sets of weight 5 and 6, which is the outer term
   $\lceil (7+2)/2\rceil=5$. The enumerated $\hat X_L$ class alone predicts 2.8 of them.
5. N1, every point. The enumeration agent built the cheapest N1 set for every point and noise model, and the verifier
   rebuilt it with its own code. The weight-2 set is kept and fails in o5c33 with probability 0.49 per mask value. It
   is never kept in o5c33_ce or o7c33, 0 of 9216 runs each. The weight-3 set passes in o5c33_ce. Sampling two faults
   over all locations found 4 score-blind N1 pairs in 3 million shots of o5c33 and none in 4 million of o5c33_ce,
   where 4.6 were expected.
6. Every other point: the cheapest set of each class built by hand and run through the engine with 512 seeds. These
   are upper bounds: $t\le3$ for N1 at $w=7$ and 9, and $t\le d_X^{\rm cat}$ for the $\hat X_L$ class.

7. o9c33 SD6, pairs. We sampled exactly two faults over all 9,893 locations, 4 million shots, with the verifier's
   code (`verify/runs/s2all_o9c33*`): 40 failing pairs, $A_2=490\,[338,667]$, all at 16 dB or below, so
   $A_2(\ge30\ {\rm dB})<37$ at 95%.

## 6. Simulation ladder

### 6.1 Pipeline

Each chunk of 100,000 attempts runs the engine with abort on every PS detector, then `t60t.py`, the production pass
acceptance with policy `tl2s`, the X-sector LiftGap2 decoder and the Z-sector decoder with catalyst transients. The
decoder prior $q$ scales with $p$ as the sweep's $q_0$ rule. We score kept attempts by $g=\min(g_X,g_Z)$ and cut in fault
units. LiftGap2 gives gap 0 to any sector with more than 18 fired detectors, so such an attempt is rejected at every
cut above 0. This takes 5.7% of the $9\times9$ point's kept attempts at $10^{-3}$, 71% at $2\times10^{-3}$, and 5.2% and
33% of o7c33's at $2\times10^{-3}$ and $3\times10^{-3}$. It does not touch $Y_{\max}$, and $P$ at any positive cut stays the
infidelity of what the protocol keeps. We fit the $9\times9$ exponents only up to $10^{-3}$, and report $P$ only for
$u\ge0.5$.

Coverage. Every point except o5c33_ce has 100,000 attempts at $10^{-4}$ and at each of $3\times10^{-3}$,
$5\times10^{-3}$ and $10^{-2}$, 1 million at $2\times10^{-4}$, and 1 to 10 million at $5\times10^{-4}$, $10^{-3}$ and
$2\times10^{-3}$ under SD6. Under SI1000 the points have 1 million per value of $p$, and o5c33 and o7c33 have 5 million at
$10^{-3}$ and $2\times10^{-3}$. o5c33_ce runs from $2\times10^{-4}$ to $2\times10^{-3}$ under SD6 and at $10^{-3}$ and
$2\times10^{-3}$ under SI1000. The three 15-qutrit points keep no attempt at $10^{-2}$, so their yield there is below
$2.3\times10^{-5}$ at 90%, and the decoder has nothing to decode.

### 6.2 Exponents

We fit $k_i\sim{\rm Poisson}\bigl(n_i\,a\,(p_i/10^{-3})^t\bigr)$ by maximum likelihood, with $n_i$ the kept attempts and
$k_i$ the failures at the cut, over $2\times10^{-4}\le p\le2\times10^{-3}$, and give the 68% profile interval of $t$.
"Scaled" marks intervals widened by $\sqrt{{\rm deviance}/{\rm dof}}$ where a single power law fits badly. So $t$ is the
slope of the failure rate. The slope of $P$ is the same within errors except for o5c33, where the share of $F=1/2$
failures falls with $p$ and the slope of $P$ is $2.71\pm0.07$. The failure counts are those inside the window.
Cultivation is scored the same way from our exact-T runs of the sweep. Its $d_1=3$ power law is poor under both noise
models, and its exponent moves from 2.47 to 2.93 with the window.

SD6, window $2\times10^{-4}$ to $2\times10^{-3}$, for o9c33 to $10^{-3}$:

| point | $t$ at $u=1$ | failures | $t$ at $u=1.5$ | failures | $t$ at $u=2$ | failures |
|---|---|---|---|---|---|---|
| o5c33 | 2.62 [2.56, 2.68] | 1000 | 2.47 [2.33, 2.60] | 200 | 2.25 [1.94, 2.56] | 31 |
| o5c33_ce | 2.79 [2.69, 2.90] | 609 | 2.60 [2.37, 2.85] | 91 | no failure | 0 |
| o7c33 | 3.85 [3.69, 4.03] | 315 | 3.79 [3.37, 4.25] | 39 | 3.11 [2.27, 4.06] | 5 |
| o9c33 | 2.45 [2.02, 2.89] | 41 | 2.50 [1.92, 3.10] | 22 | 1.89 [1.13, 2.69] | 11 |
| o7c35 | 3.62 [3.15, 4.10] scaled | 41 | 3.80 [2.96, 4.63] | 4 | too few | 1 |
| o7c53 | 3.76 [3.56, 3.97] | 114 | 3.63 [3.15, 4.17] | 14 | too few | 1 |
| o7c53_g5 | 3.67 [3.46, 3.91] | 74 | 3.62 [3.08, 4.21] | 10 | too few | 1 |
| cultivation $d_1=3$ | 2.66 [2.54, 2.78] scaled | 3647 | 2.25 [2.17, 2.34] | 472 | 2.42 [2.23, 2.60] | 101 |
| cultivation $d_1=5$ | 2.46 [2.37, 2.55] | 404 | 2.39 [2.17, 2.63] | 60 | 5.1 [3.6, 7.0] | 7 |

SI1000, same windows:

| point | $t$ at $u=1$ | failures | $t$ at $u=1.5$ | failures | $t$ at $u=2$ | failures |
|---|---|---|---|---|---|---|
| o5c33 | 2.64 [2.50, 2.78] scaled | 956 | 2.59 [2.23, 2.97] scaled | 139 | 2.56 [2.16, 2.99] | 34 |
| o5c33_ce | 2.68 [2.54, 2.83] | 494 | 1.72 [1.20, 2.25] | 30 | 2.6 [0.5, 4.7] | 2 |
| o7c33 | 3.71 [3.48, 3.97] | 200 | 3.07 [2.60, 3.58] | 34 | 3.5 [2.0, 5.4] | 3 |
| o9c33 | too few | 4 | too few | 2 | too few | 0 |
| o7c35 | 3.23 [2.77, 3.74] | 20 | 3.71 [2.89, 4.69] | 7 | too few | 1 |
| o7c53 | 4.06 [3.22, 5.01] scaled | 20 | too few | 2 | too few | 0 |
| o7c53_g5 | 4.41 [3.71, 5.23] | 14 | 4.43 [3.06, 6.23] | 3 | too few | 1 |
| cultivation $d_1=3$ | 2.60 [2.50, 2.71] scaled | 4239 | 2.64 [2.40, 2.88] scaled | 456 | 2.33 [2.16, 2.50] | 104 |
| cultivation $d_1=5$ | 2.29 [2.23, 2.35] | 787 | 2.00 [1.91, 2.10] | 265 | 2.89 [2.55, 3.25] | 35 |

"Too few" means failures at fewer than two values of $p$ inside the window. The SI1000 rows other than o5c33, o5c33_ce
and o7c33 rest on 1 million attempts per value of $p$.

Against the rule, as follows:

1. o7c33, o7c53 and o7c53_g5 at $u=1$ sit at 3.7 to 3.9, the outer term 4. For o7c33 a fit of
   $A_3p^3+A_4p^4$ gives $A_4\approx1.8\times10^7$ per kept attempt, while the weight-3 classes that survive a cut of
   one unit add up to about $10^3$ in the enumeration. So they take over only below about $5\times10^{-5}$. At $u=2$,
   o7c33 gives $3.1\,[2.3,4.1]$ from 5 failures in the window, as the floor predicts.
2. o5c33 sits at 2.6 at $u=1$ and 2.25 at $u=2$, between the N1 weight 2 and the outer term 3. A model
   $A_2p^2+A_3p^3$ fits it as well as the single power law.
3. o5c33_ce has no failure at $u\ge2$ in 7.5 million kept attempts under SD6, where o5c33 has 31.
4. o9c33 sits at 2.45 at $u=1$, where N2 at 40 to 50 dB survives the cut. At $u=2$ it gives $1.9\,[1.1,2.7]$ from 11
   failures at two values of $p$. Those failures have $F=1/4$ or $1/2$, the signatures of the $\hat X_L$ class and N1.
   No failing pair of o9c33 scores above 16 dB in 4 million two-fault shots. If the 11 failures were pairs they would
   need $A_2\approx6$ above 60 dB, which that sample cannot rule out, since it bounds $A_2$ only below 37. So the o9c33
   floor is consistent with 3 but not settled. We did not minimize these failures.
5. o7c35 at 3.6, scaled, sits between its floor of 3 and its outer term of 4.

### 6.3 The catalyst readout test

The rule predicts that one more catalyst readout after gate 2 removes the weight-2 N1 class from o5c33 and lifts its
floor to 3. We cut o5c33 at $u\ge2$ and o5c33_ce at the cut that keeps the same share of its kept attempts, because
the extra cycle lowers o5c33_ce's scores by 2 to 5 dB. At each $p$ we condition on the total number of failures of
the two designs, so that neither rate is treated as exact. The results are as follows:

| noise | $p$ | o5c33 cut, kept | o5c33 failures ($F=1/2$) | o5c33_ce cut, kept | o5c33_ce failures ($F=1/2$) |
|---|---|---|---|---|---|
| SD6 | $2\times10^{-4}$ | 74.0 dB, 835,464 | 1 (1) | 71.0 dB, 827,295 | 0 (0) |
| SD6 | $5\times10^{-4}$ | 66.0 dB, 5,535,797 | 8 (7) | 62.9 dB, 2,130,761 | 0 (0) |
| SD6 | $10^{-3}$ | 60.0 dB, 1,137,278 | 13 (11) | 57.4 dB, 1,054,589 | 0 (0) |
| SD6 | $2\times10^{-3}$ | 54.0 dB, 224,656 | 9 (8) | 49.6 dB, 197,062 | 3 (0) |
| SD6 | pooled | | 31 (27) | | 3 (0) |
| SI1000 | $10^{-3}$ | 60.0 dB, 1,427,910 | 12 (9) | 58.8 dB, 1,101,926 | 1 (1) |
| SI1000 | $2\times10^{-3}$ | 54.0 dB, 274,096 | 19 (17) | 52.0 dB, 201,751 | 1 (0) |
| SI1000 | pooled | | 31 (26) | | 2 (1) |

Under equal failure rates per kept attempt, the probability of seeing as few failures in o5c33_ce as we did is
$1.2\times10^{-5}$ under SD6 and $3.1\times10^{-6}$ under SI1000, and for the $F=1/2$ failures alone $2.4\times10^{-7}$
and $5.9\times10^{-6}$. The three SD6 failures of o5c33_ce at $2\times10^{-3}$ have $F\ne1/2$, so they belong to other
classes. The yield cost of the extra cycle is $\Delta B=57$ under SD6 and 41 under SI1000.

### 6.4 Figures

`figs/fig_yield` shows $B$ per point, census against the fit to the simulated yields. `figs/fig_P_u1` and
`figs/fig_P_u2` show $P$ against $p$ at cuts of 1 and 2 fault units, with the outer ladder, the catalyst ladder, the
readout test and cultivation side by side. `figs/fig_tradeoff` shows $P$ against $Y$ at $10^{-3}$.

## 7. Using the rule

To aim at a floor exponent $t$, every term of $t_{\rm floor}$ must reach $t$. For a $7\times7$ outer code, $t=4$ needs
$d_X^{\rm cat}\ge4$, which the $5\times3$ catalyst gives, any 3-group partition, since $2+5-3=4$, and $c\ge4$. One end
cycle gives $c=4$ for $w=7$ at a cost of about 60 in $B$. So o7c53 with `cat_end='z'` is the cheapest $t=4$ point we can
predict, at $B\approx1610$ under SD6. We did not simulate it. At its yield its floor sits below what sampling reaches in
$10^{-4}\le p\le10^{-2}$, so its check would be the exact enumeration. For $t=5$ at $u=1$ the $9\times9$ outer code is
needed, with the 5-group $5\times3$ catalyst and $c\ge5$, for example `cat_every=2`.

For a general CSS outer code, BB codes included, the rule reads the same with these inputs, as follows:

1. $w$ is the weight of the $\bar Z$ we act on, at least 12 for $[[144,12,12]]$. The catalyst waits through $2w$
   layers, so $B$ grows with $w$, and $c=\lceil w/\text{cat\_every}\rceil$ grows with it at fixed `cat_every`.
2. $d_{\rm out}$ is the circuit distance of the outer memory under its schedule, which stim gives from the mirror.
3. The catalyst terms do not depend on the outer code.

## 8. Reviews and corrections

Three reviewers checked the work independently, and each finding went back into the numbers above, as follows:

1. Yield (`review_yield/REVIEW.md`). $B$ confirmed by direct sampling to 0.34%. The census code and the single-fault
   safety hold. The $C$ fits needed a stated window and errors scaled for $\chi^2$, which section 3.3 now has.
2. Fits and statistics (`review_fits/REVIEW.md`). Every cell rebuilt from raw chunks matches exactly. The exponent
   fits and intervals hold, except cultivation $d_1=3$, whose interval is now scaled. A constant $C$ is rejected for
   o9c33, so section 3.3 adds a $p^3$ term. The readout test first treated o5c33's rate as exact and used the same $u$
   on both designs. It now conditions on the total failures and matches the kept share. Our first comparison of the
   floor with the data divided by $Y_{\max}$ once too often. The per kept attempt rate is $A_cp^{t_c}$, which
   `EXACT.md` now uses too.
3. Fault distances (`verify/VERIFY.md`). N1 confirmed with independent constructions. The score-blind $\hat X_L$
   coefficient was 92.4 for the first family and is 136 for the whole X-only class. With Z parts allowed it is 275.
   No high-score pair exists in o7c33, the column-X pairs reach 11 dB rather than 3, and the pair reduction is safe.
   Its accounting misses one filter, which `EXACT.md` notes.
4. Our first hypothesis, $t_{\rm floor}=\min(d_X^{\rm cat},2+d_X^{\rm cat}-g_X,d_{\rm out},2d_Z^{\rm cat})$, was wrong.
   It missed the readout term $c$, so it predicted floors of 4 and 5 for the $5\times3$ catalyst points, where the true
   floor is 3, and a floor of 3 for o5c33, where it is 2.
5. The review of the native BB pass (`studies/BB/pass72/REVIEW.md`, Oct 27) found the four-fault member of the column-X
   class. It is one zero-syndrome control flip in each gate, each made by an X just before and an X just after the
   column's layer.
   It traced the set on all four final surface circuits and on o7c33 and o7c53, and every one accepts it with $F=1/4$
   and no detector. Its coefficient in the surface pass is about 3, so it adds about $3p^4$ and changes no number here.
   The column-X pairs, the weight-3 decoder-model logical of `stimdist.py` and the column-X triple of `EXACT.md` are
   smaller members of the same class. The review also found the cheapest failing $\hat Z_L$ set, a $\hat Z_L$ before
   gate 1 plus a gate-2 bracket, at $d_Z^{\rm cat}+2$ faults. The floor at the top carries both changes. The constant 4
   goes away only if some check reads the column qubit during its own layer.

## 9. Limits

1. The ladder is the plain pass. The final designs add PC, PI, RC, PIG0 and SF0, which change the catalyst rule and
   so the readout classes, and growth, which adds to the outer coefficient. Each add-on needs its own census and class
   check before the rule applies to it.
2. The exact pair enumeration is complete only for o7c33 SD6, and part of it is importance sampled. Every other point
   has upper bounds by construction plus the simulated slopes. The coefficients are lower bounds, because some triple
   families were not enumerated.
3. Sampling cannot reach the floor of a $t\ge4$ point inside $10^{-4}\le p\le10^{-2}$ at its yield, so those floors
   rest on enumeration, which we have not done for them.
4. The fitted exponents are effective slopes over $2\times10^{-4}$ to $2\times10^{-3}$. Where two classes of different
   $t$ are present, the slope lies between them.
5. The decoder's limit of 18 fired detectors per sector costs yield at a cut for large codes at $p\ge10^{-3}$. A
   decoder without that limit would raise the $9\times9$ point's yield at a cut there.

## 10. Files

Everything is under `studies/LADDER/` on the cluster and on the laptop mirror.

| file | contents |
|---|---|
| `NOTES.md` | working notes |
| `code/build_ladder.py`, `code/batch.py`, `code/lrun.sh` | circuits, queue and chunk runner |
| `code/ana.py`, `code/fit.py`, `code/table.py`, `code/report_tables.py`, `code/ctest.py`, `code/fig.py` | scoring, fits, tables, readout test, figures |
| `code/groups.py` | control-group overlaps |
| `out/<point>_<noise>_<p>/` | chunks, engine records gzipped, decoded npz (cluster only) |
| `out/ana.json`, `out/fits.json`, `out/tables.md`, `out/ctest.txt` | pooled numbers, fits, tables |
| `census/CENSUS.md`, `census/census.json`, `census/res/` | single-fault census |
| `exact/EXACT.md`, `exact/exact.json` | fault enumeration |
| `review_yield/`, `review_fits/`, `verify/` | the three reviews |
| `figs/` | figures, png and pdf |
| `seeds.txt` | seed ledger |

To rebuild the numbers from the chunks, run on a node with the venv:

```
python3 studies/LADDER/code/ana.py --json studies/LADDER/out/ana.json
python3 studies/LADDER/code/fit.py studies/LADDER/out/ana.json --cult studies/ORCH/cc/sweep/cult --pwin 2e-4,2e-3 --out studies/LADDER/out/fits.json
python3 studies/LADDER/code/report_tables.py studies/LADDER/out/fits.json studies/LADDER/out/ana.json
python3 studies/LADDER/code/ctest.py SD6 2
python3 studies/LADDER/code/fig.py studies/LADDER/out/fits.json studies/LADDER/figs
```
