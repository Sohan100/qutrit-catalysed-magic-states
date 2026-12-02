# Independent check of `exact/EXACT.md` (Oct 25 2026)

We checked four claims of the exact agent with our own fault constructions, our own PIR reader and enumerations, the
production engine `data/R12R_rtcorr/engine/protosim_r12` and the production decoder calls of
`root/tmp/claude-0/scratch/t60t.py`. We ran none of the exact agent's code. In check 4 we read two of its output files
as labels only (which faults touch Q, which pairs it kept). Everything is at $p=10^{-3}$, SD6, decoder prior
$q=9\times10^{-5}$.

## Verdicts

| claim | verdict | what disagrees |
|---|---|---|
| 1. N1, $t_{\rm N1}=c$ | holds | nothing. The score-blind half applies to the mask placement where the last gate-2 readout is the one left firing |
| 2. class 1, $A=92.4$ | holds with a correction | 92.4 is reproduced for their family ($86.8\pm4.1$). The whole $\hat X_L$ triple class at $\ge85$ dB is $136\pm5$ |
| 3. no failing pair at $\ge45$ dB (o7c33), none at $\ge85$ dB (o5c33_ce, o7c33) | holds | nothing on the claim. Side point. Column-X pairs reach 11 dB, so "any cut above 3 dB removes them" (EXACT section 2) is wrong |
| 4. pair reduction safe | holds, with a correction to the counts | no unsafe rule, no counterexample. EXACT 4.2 leaves out a fourth filter that drops 174,109,072 pairs |

## Tools (all in `verify/code/`)

* `vpir.py` reads a PIR: every noise location with line, target, flat index, tick, op, rate and qudits, written from
  `core/TRACE_FORMAT.md` and spec section 4.6.
* `vrun.py` runs fault sets as `direct forcemulti=<lists> per=<n> abort=1` on a copy of the circuit whose noise rates
  are all 0 (so the listed faults are the only ones, each list run $n$ times with fresh random ideal outcomes), and
  decodes with `Dec`, the calls of `t60t.py` (SoftAnalyzer `tl2s`, LiftGap2 in both sectors, transient extras). The
  transient frequencies $f_1$ are fitted once on the first production chunk of the circuit (`runs/f1_<design>.json`),
  as `t60t.py` does on the chunk it decodes.
* Check of the zero-rate method against `trace` on the original circuit (`vcheck.py`, o5c33): every `FAULT` line of
  the trace names the location, op and tick our reader gives, and acceptance-and-failure over 40 trace seeds was
  $0.60$ and $0.43$ against $0.48$ and $0.51$ with forcemulti (binomial error about 0.08), all with $F=1/2$ and the
  same score range.

Seeds: 400001 to 400003, 400101 to 400180, 500001 to 500003, 500084 to 500104, 500140 to 500178 (ledger notes
each). 500105 to 500139 were logged but never used (that run died on a stale NFS handle after we rewrote its script
while it ran) and we did not reuse them.

## Check 1. N1

Construction (`n1.py`, 256 runs per fault list). For boundary catalyst qutrits $q\in\{0,3,8\}$ (one Z check each) we
put $\hat X$ or $\hat X^2$ (TDEP1) on $q$ in the idle tick right before its first gate-2 CC, after its last contact
with the pre-gate-2 readout. Masks are measurement errors (TXERR before the TM) on the ancilla of $q$'s Z check, in a
gate-2 readout, value 1 or 2. We also tried a reset-error mask (TXERR after the ancilla's TR). The gate-2 readouts
are catc4 and catc5 in o5c33 ($c=2$), catc4 to catc6 in o5c33_ce ($c=3$) and catc5 to catc7 in o7c33 ($c=3$).

| design | set | shots | accepted and failing | $F$ | score of the failures | share $\ge85$ dB |
|---|---|---|---|---|---|---|
| o5c33 | $\hat X$ alone | 1536 | 0 | | | |
| o5c33 | $\hat X$ + mask on catc4 (catc5 fires) | 3072 | 0.491 | 1/2 | 21.0 to 92.4 dB, the blind ones at 88.2 to 92.4 | 0.52 |
| o5c33 | $\hat X$ + reset-error mask on catc4 | 512 | 0.479 | 1/2 | same | 0.51 |
| o5c33 | $\hat X$ + mask on catc5 (catc4 fires) | 3072 | 0.500 | 1/2 | 0.5 to 41 dB | 0 |
| o5c33_ce | $\hat X$ + one mask (any of catc4 to catc6, either value) | 9216 | 0 | | | |
| o5c33_ce | $\hat X$ + masks on catc4, catc5 (catc6 fires, 1024 runs with a reset-error mask) | 7168 | 0.247 | 1/2 | 20.7 to 87.7 dB | 0.52 |
| o5c33_ce | $\hat X$ + masks on catc4, catc6 | 6144 | 0.250 | 1/2 | 21.9 to 86.5 dB | 0.15 |
| o5c33_ce | $\hat X$ + masks on catc5, catc6 | 6144 | 0.249 | 1/2 | 0.5 to 40.8 dB | 0 |
| o7c33 | $\hat X$ + one mask (any of catc5 to catc7) | 9216 | 0 | | | |
| o7c33 | $\hat X$ + masks on catc5, catc6 (catc7 fires, 1024 runs with a reset-error mask) | 7168 | 0.251 | 1/2 | 11.7 to 95.1 dB | 0.50 |
| o7c33 | $\hat X$ + masks on catc5, catc7 | 6144 | 0.244 | 1/2 | 16.1 to 95.1 dB | 0.24 |
| o7c33 | $\hat X$ + masks on catc6, catc7 | 6144 | 0.244 | 1/2 | 4.8 to 53.4 dB | 0 |

Per fixed mask value the weight-$c$ set is accepted with probability $2^{-(c-1)}$ when one readout is left firing, as
claimed. The weight-2 set passes in o5c33 and never passes in o5c33_ce or o7c33 (0 of 9216 each). The weight-3 set
passes in o5c33_ce.

Why tl2s accepts it. An X-type error on $q$ is seen only by the one Z check that contains $q$. Every layer of gate 2
conjugates it by $\hat C$ in the branches with $v_r=1$, so each gate-2 readout of that check gives $\pm h_q$, never 0,
with the sign set by the parity of the layers since the error. The readout therefore fires every time and projects the
outer code on that parity. tl2s rejects a check only when it fires in two or more slots, so with $c-1$ readouts
cancelled by masks the check fires once and looks like one measurement error. The X checks do not see an X-type error,
and the final readout is a TMX, which an X-type error does not change, so the final syndrome stays 0 and $\lambda=1$.
No PS detector is touched. The last readout measures the parity of all $w$ columns, that is $\bar Z$, so the output is
projected on a $\bar Z$ eigenstate and $F=1/2$. When the earlier, masked readouts projected on even partial parity the
outer code sees nothing and the score sits at the cap.

Small points. The "about half score-blind" holds for the placement where the masks sit on the earlier readouts. With
the last readout masked the scores stay below 54 dB, and with a middle readout left firing the blind share is 0.15 to
0.24. In o5c33_ce the cap is 87.7 dB, so its blind N1 sets clear the 85 dB line by only 1.5 to 2.7 dB.

Verdict. Holds.

## Check 2. Class 1 coefficient for o7c33 SD6

Method (`xl.py`). Every single fault (location times Pauli of its channel) on catalyst qutrits and CC gates is pushed
through the qutrit Clifford ops (TSUM, TSUMI, resets, measurements) by our own frame code until each affected data
qutrit reaches its next CC (its contact). Candidates are the faults whose data effect at contact is X-type only. This
includes X-check ancilla hooks (an X on the ancilla mid-cycle spreads to the later data of that check). We then list
every triple of candidates whose data effects add to an X logical for some choice of signs (a fault before an extra
layer is negated in half the branches), weight it by its rate product, draw triples in proportion to that weight, run
each 16 times and decode. $A=W\,\overline{P}/p^3$ with $W$ the total weight and $\overline P$ the mean
acceptance-and-failure.

Facts on the way. qsurf 3x3 has 16 weight-3 X logicals (8 supports, two signs). No pair of candidate effects adds to
an X logical, so class 1 has no $t=2$ member. A first run (seed 500001) that allowed only same-sign sums gave
$A_{\ge85}=66.8\pm3.8$. The sets whose sum is logical only after a sign flip add $47\pm3$ more (window t25 to
t53), and their sampler includes them, so we kept them.

| family | runs (triples x 16) | $A$ all scores | $A$ at $\ge85$ dB |
|---|---|---|---|
| their family: contacts in t25 to t53, spread $\le12$ ticks | 8000, 16000, 16000 | $178\pm6$ (theirs $181.5\pm1.2$) | $86.8\pm4.1$ (theirs 92.4) |
| contacts in t25 to t53, any spread | same | $340\pm7$ | $107.6\pm4.4$ |
| at least one contact in gate-2 layers 3 to 6 (t61 to t76) | 16000, 16000 | $\approx370$ | $27.9\pm2.3$ |
| a contact before t25, or at the final readout | 16000 | 39 | $0.4\pm0.4$ |
| all $\hat X_L$ triples | | $\approx750$ | $136\pm5$ |

Spread uses their convention (fold tick of the layer, or the target's own CC tick for a fault inside the layer).
Largest score-blind parts (pooled over the runs that cover them): one fault before gate-1 layer 6 and two after it,
$33\pm3$. Two before, one after, $28\pm2$. All three between the gates, $19\pm3$. Two between the gates and one between
gate-2 layers 2 and 3, $8\pm1.5$. So the pure "between the gates" picture accounts for only a seventh of the class.

So their number is right for their family (6% below it, 1.4 standard errors), but the family covers only about two
thirds of the class. The 12-tick spread cut drops $\approx21$ and the window end at t53 drops $\approx28$ at
$\ge85$ dB. With their N1 and class-2 numbers the score-blind floor of o7c33 SD6 becomes
$A_3\ge136+13.7+0.7\approx150$ instead of 107, that is $3.7\times10^{-7}$ per kept attempt at $p=10^{-3}$.

Verdict. Holds with a correction (class 1 at $\ge85$ dB is $136\pm5$, not 92.4).

## Check 3. Strat k=2 over all locations

Method (`strat2.py`, `strat_ana.py`). Engine `strat k=2` over every main location (5761 for o7c33, 2641 for o5c33_ce,
2461 for o5c33), abort=1, `logf=1` so that each shot carries its two faults, chunks of 200k shots, production decoder
as above. $A_2=f_2\,e_2(o)/p^2$ with $f_2$ the failing fraction of all shots and $e_2(o)/p^2=\binom N2(1-p)^{-2}$.
With no event the 95% upper limit is $3\,e_2(o)/(p^2\,N_{\rm shots})$. o5c33 is a positive control, since it has the
weight-2 N1 class.

| design | shots | failing | $A_2$ (95%) | highest score | $A_2$ at $\ge45$ dB | $A_2$ at $\ge85$ dB |
|---|---|---|---|---|---|---|
| o7c33 | 4.0M | 62 | 258 [194, 330] (theirs $236\pm8$) | 21.8 dB | 0 events, $<12.5$ | 0 events, $<12.5$ |
| o5c33_ce | 4.0M | 428 | 374 [338, 411] | 36.2 dB | 0 events, $<2.6$ | 0 events, $<2.6$ |
| o5c33 (control) | 3.0M | 1562 | 1579 [1501, 1660] | 92.4 dB | 8 events, 8.1 | 4 events, 4.0 ($<10$) |

The four o5c33 failures at $\ge85$ dB are all N1 pairs with $F=1/2$ ($\hat X$ on boundary qutrit 0 or 8 at t33 to t36
and a flip of that qutrit's catc4 Z readout, 88.4 to 92.4 dB). At that rate o5c33_ce would have shown about 4.6 such
events in our 4.0M shots. It showed none (Poisson probability 1%), which is the $c$ term at work.

o7c33 failures: 58 with $F=1/4$ (column-X pairs, decoded to the wrong X class) and 4 with $F=0$ (catalyst transients,
16 to 22 dB). All 62 are in the exact agent's kept engine pairs (58) or have a Q-free member (4), so none of them was
discarded by a rule. The column-X pairs are not all at 0 to 2 dB. 19 of the 58 score 5 to 11 dB (for example X on the
copy 97 of column qubit 24 at t23 and X on column qubit 3 at t39 to t42, $g_X=11.0$ dB). EXACT section 2 says any cut
above 3 dB removes this class. That is wrong. About a third of it ($A_2\approx80$) survives up to 11 dB, and
$A_2\approx58$ is left at a 10 dB cut.

Verdict. Holds. No failing pair at $\ge30$ dB in o7c33 and none at $\ge45$ dB in o5c33_ce. The limits are
$A_2(\ge45\ {\rm dB})<12.5$ and $A_2(\ge85\ {\rm dB})<12.5$ for o7c33, and $<2.6$ for both in o5c33_ce. The o7c33 limit
is loose because most of its 5761 locations are outer locations. It rules out a hidden high-score pair class larger
than about 5% of the total.

## Check 4. The pair reduction of EXACT 4.2

We read lemma 1, rules C, W' and A and their code (`exact/code/cands3.py`, `cands4.py`, `faultdb.py`, `pairs_py.py`).
The rules rest on three premises, and we checked each one.

1. Every real-time decoder reads records whose ideal value is 0. In the o7c33 PIR the decoders read 26 unlinked outer
   Z-check records and 4 catalyst preparation readouts taken before the first fold at t13, and there is no CQZ or CQX.
   So qubit frames and decoder corrections are fixed functions of the faults.
2. A fault that touches Q only through catalyst Paulis carries one Pauli with one sign history (a fault never puts
   errors on two data qutrits on different sides of a CC). Its syndrome on a check is $\pm s$ in every branch, so it
   fires a slot in every path or in none. For these faults "fires in all sampled paths" and "fires in some sampled path"
   are exact.
3. The single-fault runs behind those sets ran to the end (`singles.engine.json` and `qt16.engine.json` report 0
   aborted shots), so no late slot is missing from a fault's record.

Under these premises the four statements hold. Lemma 1 holds because a Q-free fault never reaches a fold, a CC
target, a CC control or a decoder correction, so it only adds record flips. Rule C holds because before $q_2$ the
second fault adds fixed flips and a tl2s rejection cannot be undone by later events. Rule W' holds for Pauli and
full-layer faults, and the code correctly limits it to flags when a fault applies $\hat C$ to part of a layer (flags
are qubit records, so they are deterministic). Rule A holds because the residual $\pm(D_f\pm D_g)$ stays until the end
and both relative signs are tested. The code matches the text in each case.

What we found.

1. A fourth filter that EXACT 4.2 does not list. Before W', C and A are counted, `cands3.py` keeps for each
   Q-touching fault only the partners that could rescue its sure rejection reasons (the "survivors", called rule W in
   the code's docstring). `count_pairs.py` finds 246,998,726 pairs of two Q-touching faults at distinct locations, and
   the categories that cands3 reports cover at most 72,889,654 of them. So at least 174,109,072 pairs are dropped by
   this filter. It uses the same argument as W', one side at a time, so it is safe, but 4.2 should name it and its
   counts should add up to the pair total.
2. Paths that 16 samples miss. Faults that apply $\hat C$ to part of a layer have random coset outcomes. We ran a stuck
   copy (X on the copy right after its fan-out) with its flag silenced, for every layer of both gates, 4096 runs each
   (`rare.py`). With a measurement error as silencer the pair is accepted in 1.0 to 1.6% of runs (11% for gate-2
   layer 6). With an X on the column qubit between the two unfans as silencer it is accepted at the same rate in gate
   2 and never in gate 1. $F=1$ in every accepted run, so there is no failing pair here. But a 16-sample path table
   misses a 1.2% path with probability 0.82. No rule discards a pair on the strength of such a path (the series rules
   skip these faults and the flag part is deterministic), so the rules are not affected. The same limit does apply
   to anything that combines these paths with other faults, such as the N1-shape triples and class 2.
3. Empirical test of the discarded set (`rules_test.py`). We drew 20,000 pairs of Q-touching faults in proportion to
   their rate product, and 20,000 more with ticks at most 12 apart. 18,406 and 18,005 of them were discarded by the
   reduction, that is not among the kept engine pairs. We ran each 8 times. None of the 291,288 runs was even
   accepted. The 95% upper limits on $A$ of the discarded pairs are 8.7 (all) and 2.8 (within 12 ticks) per $p^2$. In
   check 3 none of the 62 failing o7c33 pairs was a discarded pair either.

Verdict. Holds, with a correction to the accounting (the survivor filter) and the caveat above on sampled paths.
We found no counterexample.

## Files

`verify/code/`: `vpir.py`, `vrun.py`, `vcheck.py`, `n1.py`, `xl.py`, `strat2.py`, `strat_ana.py`, `rules_test.py`,
`rare.py`, `count_pairs.py`, the run scripts `run_strat.sh`, `run_strat2.sh`, `run_after.sh`, `run_after2.sh`.
`verify/runs/`: `n1_<design>.json` and logs, `vcheck_o5c33.log`, `xl_o7c33_*` (json and logs), `s2all_<design>.json`
and logs, `strat_ana.json` and log, `rules_test_s500140.json`, `rare_o7c33_s500178.json`, `count_pairs.log`,
`f1_<design>.json`. We used about 1.2 core-hours on glaser at nice 10.
