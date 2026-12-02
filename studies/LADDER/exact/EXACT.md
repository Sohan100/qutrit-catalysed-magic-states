# LADDER exact: fault distance and leading coefficient (Oct 25 2026)

All numbers are for the circuits at $p=10^{-3}$, production acceptance (tl2s) and production decoder (t60t). A fault
set fails when it is accepted and $1-F>10^{-6}$. Its score is $g=\min(g_X,g_Z)$ in dB. The decoder caps scores near
95 dB, so we call a failure score-blind when $g\ge 85$ dB (2.8 fault units at $10^{-3}$). $A$ is the sum over failing
sets of $\prod r_f$ times the acceptance-and-failure probability, with every other location silent. The other
locations keep the attempt with probability $Y=e^{-Bp}$ ($B$ from the census, $Y=0.410$ for o7c33 SD6 at $10^{-3}$)
and leave the failure in place, so the failure rate per kept attempt is $A\,p^{t}$ and per attempt $A\,p^{t}\,Y$.
Everything lives in `studies/LADDER/exact/` (code in `code/`, engine in `engine/`, runs in `runs/`).

Change of Oct 25 (reviewer): the first version divided $A p^t$ by $Y$ to get the per-kept rate. That double counted
the yield. The per-kept rates now read $2.4\times10^{-4}$ (cut 0) and $1.1\times10^{-7}$ (score-blind floor) for o7c33
SD6 at $10^{-3}$, not $5.8\times10^{-4}$ and $2.6\times10^{-7}$.

## 1. Answer

| point, noise | $t^*$ at cut 0 | $A$ at cut 0 | score of those sets | $t$ of the score-blind floor | floor classes, $A$ | hypothesis |
|---|---|---|---|---|---|---|
| o7c33 SD6 | 2 | $236\pm8$ | all below 45 dB | 3 | class 1: 275 (general, section 9), N1: 13.7, class 2: 0.7 | 3 for the floor, but the floor classes differ and $t^*=2$ at cut 0 |
| o5c33 SD6 | 2 | not computed | 21 to 92 dB | 2 | N1 with one mask, $F=1/2$ at 88 to 92 dB | predicted 3, fails |
| o9c33 SD6 | 2 | not computed | 35 to 40 dB (pairs) | $\le 3$ | class 1, N1 (95 dB) | 3, upper bound only |
| o7c35 SD6 | 2 | not computed | 16 dB (pairs) | $\le 3$ | class 1, N1 (95 dB) | 3, upper bound only |
| o7c53 SD6 | 2 | not computed | 16 dB (pairs) | $\le 3$ | N1 (95 dB). Class 1 needs 5 | predicted 4, fails |
| o7c53_g5 SD6 | 2 | not computed | 15 dB (pairs) | $\le 3$ | N1 (88 to 95 dB) | predicted 5, fails |
| o7c33, o9c33, o7c35 SI1000 | 2 | not computed | 16 to 50 dB (pairs) | $\le 3$ | class 1, N1 (95 to 105 dB) | as SD6 |
| o5c33 SI1000 | 2 | not computed | | 2 | N1 with one mask at 94 dB | predicted 3, fails |

The lower bound $t^*\ge2$ at every point and noise model is the census agent's result (no single fault is accepted
and fails, `studies/LADDER/census/res/*.json`). The upper bounds are the explicit fault sets of section 3. For o7c33 SD6
we also enumerated the pairs (section 4) and the main triple families (section 5). For the other points we did not run
the pair enumeration, so their score-blind floor is an upper bound.

## 2. The classes

N1 (new, the $F=1/2$ class). One X-type fault on a boundary catalyst data qutrit $q$ (one that sits in a single Z
check), made after the last catalyst readout before gate 2 and before $q$'s first gate-2 CC. The error rides through
every gate-2 layer. Each layer $r$ conjugates it by $\hat C$ in the branch $v_r=1$, so at every catalyst readout of
gate 2 the Z check of $q$ fires with value $(-1)^{\pi}\,h_q$, where $\pi$ is the parity of the column bits of the
layers since $q$'s error was made. The readout after the last layer measures $\pi=s=\sum_r v_r$, which is $\bar Z$.
The final readout is in the X basis and does not see an X-type error, so $\lambda$ stays 1 in both branches. It is not
$\lambda$ that keeps one parity: it is the sign of a catalyst Z-check readout. tl2s tolerates one deviation per check,
so with $c$ readouts in gate 2 we need $c-1$ faults that cancel the earlier readouts (a measurement or reset error on
that check's ancilla, or an ancilla-side TSUM fault, with the value that cancels the sign, probability 1/2 each). The
accepted shot is projected on a $\bar Z$ eigenstate: $F=1/2$. Score: when the earlier readouts project on even
partial parity there is no outer trace and the score is at the cap (88 to 105 dB). When they project on odd partial
parity the outer code sees a Z string on those columns and the score is 10 to 45 dB. So $t_{\rm N1}=c$ with
$c=\lceil w/3\rceil$ catalyst readouts in gate 2 (cat_every 3): $c=2$ for $w=5$, 3 for $w=7$ and $w=9$. It does not
depend on $d_X$, $d_Z$ or the control groups. This is why w = 7 escapes the weight-2 version (gate 2 spans the readouts
after layers 0 to 2, 3 to 5 and 6, so two masks are needed) while w = 5 has only the readouts after layers 0 to 2 and
3 to 4. For w = 9 the full-parity version also needs two masks (readouts after 0 to 2, 3 to 5, 6 to 8), so in our
search o9c33 has no score-blind pair. Its pairs (class N2 below) reach 40 dB.

Example sets, o5c33 SD6 (from minimizing production failures, `runs/mine/min_o5c33_SD6_0.001.json`):

| faults | acc-and-fail | $1-F$ | scores (dB) |
|---|---|---|---|
| TDEP1 $\hat X$ on qutrit 6 at t35, TXERR on Z-check ancilla 14 at t41 (value 2) | 121/256 | 0.5 | 25.2, 88.2 |
| TDEP1 $\hat X^2$ on qutrit 8 at t37, TXERR on ancilla 16 at t46 | 119/256 | 0.5 | 23.8, 89.6 |
| TDEP2 on (ancilla 21, qutrit 3) $\hat X\otimes\hat X^2$ at t32, TXERR on ancilla 14 at t46 | 130/256 | 0.5 | 25.2, 88.2 |
| `ub_point.py` construction: $\hat X$ on qutrit 0 after the shift, one mask | 0.53 | 0.5 | 21.0, 92.4 |

For o7c33 SD6 the construction needs two masks (`ub_o7c33.py`, sets `n1_*`): acceptance-and-failure 0.23 to 0.26 per
sign choice, $F=1/2$, about half of it at 95.1 dB.

N2 (pairs, low score). The same X-type error made after the first catalyst readout of gate 2, one mask. It measures
the parity of the later columns (4 of 7, 6 of 9), which the decoder completes to $\bar Z$: $1-F=1$ at 16 to 17 dB
(w = 7), 40 to 50 dB (w = 9). Two faults at every point.

Column-X pairs (pairs, score 0 to 2 dB). Two X faults on column qubits (for example X on column qubit 10 before its
gate-1 fan-out at t11 and again at t36) are accepted and decoded to the wrong X class: $1-F=0.75$. The X-sector
decoding model has circuit distance 3 (`stimdist.py`: two X on column qubit 3 at ticks 11 and 18 plus the soft
$\lambda$ flip of probability $q$ are undetectable), so the decoder sees two equally good explanations. This is the
largest part of $A$ at cut 0 (about 221 of 236 for o7c33). Any cut above 3 dB removes it.

Catalyst transients (pairs, 10 to 43 dB). A catalyst Pauli made at one time and cancelled or masked before its
second readout (tl2s tolerates one readout) measures a partial column parity. When that covers 4 or more columns the
decoder completes it to $\bar Z$ ($1-F=1$), or the readouts measure a partial parity that leaves $F=1/2$. Example from
the production failures of o7c33: HDEP2 $\hat Z$ on qutrit 2 after its CC at t13 and TDEP1 $\hat Z$ on qutrit 2 at
t28 (acceptance-and-failure 0.145, $1-F=1$, 15.5 dB).

Class 1 (hypothesis item 1, holds). Catalyst $\hat X_L$ completed between the gates: $d_X$ faults, $F=1/4$,
deterministic, 95.1 dB (o7c33: X on qutrits 0, 1, 2 at t46, acceptance-and-failure 1). An $\hat X_L$ made between
gate-1 layers 5 and 6 fails with $1-F=1$ at 95.1 dB (probability 0.74), one made between layers 2 and 3 does not
fail, as the hypothesis said.

Class 2 (hypothesis item 2, holds, small). Stuck copy (X on copy 98 after its fan-out, or X right after its reset at
t36), its flag silenced (measurement error at t43), and $d_X-g_X=1$ completion fault: acceptance-and-failure about
1/81 per completion, $F=1/4$ at 95.1 dB.

Two catalyst $\hat Z_L$ (hypothesis item 4, holds). Six faults, $\hat Z_L$ at t23 and at t71: acceptance-and-failure
0.35 to 0.41, $1-F=1$, 95.1 dB in about half.

Outer code (hypothesis item 3). The stim mirror with the production arguments has circuit distance 7 in the Z sector
(seven Z on the row-0 data at the start) and 3 in the X sector (the soft $\lambda$ edge above). Physical outer failures
at high cuts need 7 faults. We did not run the 7-fault set through the engine.

## 3. Upper-bound runs (task 1)

`code/ub_o7c33.py` (o7c33 SD6, 512 seeds per set, `runs/o7c33_SD6/ub.json`) and `code/ub_point.py` (every other
point, class 1, N1 and N2, 512 seeds, `runs/points/ub_<name>_<noise>.json`):

| point | class 1 ($t=d_X$) | N1 | N2 (pair) |
|---|---|---|---|
| o7c33 SD6 | t=3, 1.0, 95.1 dB | t=3, 0.23 to 0.26, $F=1/2$, 95.1 dB in half | t=2, 0.11 to 0.12, $1-F=1$, 17.3 dB |
| o5c33 SD6 | t=3, 1.0, 92.4 | t=2, 0.48 to 0.53, $F=1/2$, 92.4 in half | none (the error is read once) |
| o9c33 SD6 | t=3, 1.0, 95.1 | t=3, 0.24 to 0.26, $F=1/2$, 35.6 to 95.1 | t=2, 0.12 to 0.14, $1-F=1$, 39.7 |
| o7c35 SD6 | t=3, 1.0, 95.1 | t=3, 0.23 to 0.26, 95.1 in half | t=2, 0.11 to 0.14, 16.3 |
| o7c53 SD6 | t=5, 1.0, 95.1 | t=3, 0.23 to 0.26, 95.1 in half | t=2, 0.11, 16.3 |
| o7c53_g5 SD6 | t=5, 1.0, 95.1 | t=3, 0.23 to 0.26, 88.5 to 95.1 | t=2, 0.11, 15.4 |
| o7c33 SI1000 | t=3, 1.0, 101.9 | t=3, 0.24 to 0.27, 101 to 102 | t=2, 0.11 to 0.13, 17.2 |
| o5c33 SI1000 | t=3, 1.0, 93.6 | t=2, 0.49 to 0.52, 93.6 in half | none |
| o9c33 SI1000 | t=3, 1.0, 105.1 | t=3, 0.24 to 0.26, 45 to 105 | t=2, 0.12 to 0.13, 49.7 |
| o7c35 SI1000 | t=3, 1.0, 101.9 | t=3, 0.24 to 0.27, 95 to 102 | t=2, 0.11 to 0.12, 16.5 |

o7c53 and o7c53_g5 under SI1000 have no production chunk for the decoder prior $f_1$, so we did not run them.

We also minimized the production failures with $g\ge30$ dB (`code/mine.py`, `code/minimize.py`, 4 to 11 chunks per
point, `runs/mine/`, `runs/points/min_*.json`). o5c33 SD6: of 60 failures, 24 reduce to pairs, 20 of them N1-type with
$F=1/2$. o7c33 SD6: of 8 failures one reduces to a pair (the $\hat Z$ transient above). o9c33: 2 of 2 reduce to pairs
(a column-X pair, and an N2-type pair at 34.6 dB). o7c35: one column-X pair. o7c53 and o7c53_g5: no pair among the
failures above 30 dB.

## 4. Pairs of o7c33 SD6 (task 2): reduction and result

### 4.1 Tools

The private engine `engine/protosim_x` (R12R source plus a `multi` mode) runs many fault lists with given seeds and
writes per shot the fired detectors with values, frames, final string, $\psi_{\rm out}$, the log path probability
(product of the probabilities of the engine's random choices), the footprint of Q events and the flipped records. It
stops a shot early once tl2s has rejected it (`series=` with `abort=1`). We checked that the path probabilities equal
the products of the `CHOICE` probabilities of `trace` on the same fault lists. `code/dec.py` makes exactly the calls of
`t60t.py`, with the transient prior $f_1$ fitted once on a production chunk. On production chunk s200002 it reproduces
the production npz exactly (gX, gZ and F identical on all 40,398 kept attempts, 45 failures both).

### 4.2 The reduction

A fault is Q-free if alone it causes no Q event: no nonzero catalyst frame at a fold or on a CC target, no X frame on
a CC control at its CC, no real-time decoder correction. Of the 51,177 single faults, 28,925 are Q-free and 22,252
touch Q (18,642 only through catalyst Paulis, 1,762 through full-layer control flips, 1,848 through control flips on
part of a layer).

Lemma 0. Frames propagate linearly. Every RTDEC of these circuits reads linear forms of records with ideal value 0,
so its correction is a function of the record flips (`code/rtdec.py`). If a decoder corrects on the pair's flips as it
does for each fault alone, the frames of the pair are the sum of the frames of the two faults.

Lemma 1. Let $g$ be Q-free and let every decoder correct as for each fault alone. Then the pair $\{f,g\}$ runs as $f$
alone with $g$'s flips added. At every fold, CC and decoder the frame is $f$'s, so $Q$, the random choices with their
probabilities and every ideal record value are $f$'s. Detector values (mod 2 or 3), the final string and the outer
frames add $g$'s flips, and $\psi_{\rm out}$ is $f$'s. Check (`code/val_lemma.py`): 400 random pairs, 32 engine seeds
each, running $f$ alone and the pair on the same engine streams. All 12,800 shots agree seed by seed (detector values,
final verdict, logical frame parities, path probability).

`code/pairs_py.py` evaluates every pair with a Q-free member this way: Q-free faults are deterministic (their 4
samples agree, checked), faults that touch Q enter through 16 engine samples each. It applies tl2s and the production
decoders to the sums and decodes every distinct syndrome once. Pairs of two pure-outer Q-free faults are always
accepted with ideal $\psi_{\rm out}$, so they fail only if a sector decoder errs: we decoded all 236,280 X-sector and
364,990 Z-sector key pairs and none fails. For a Q-touching path accepted alone with $F=1$ plus a pure-outer fault, the
pair fails iff a decoder decision changes, again decided on distinct keys. A rejected path is rescued by a Q-free fault
only if that fault cancels a fired detector of every rejection reason or flips a bad final string.

The pairs where both faults touch Q, or where a decoder corrects differently, go to the engine unless one of three
rules rejects them in every path (`code/cands3.py`, `code/cands4.py`):

1. Rule C (causality). Let $e_1$ precede $e_2$ and let $q_2$ be $e_2$'s first Q contact or the tick of a decoder it
   feeds. Before $q_2$ the run is $e_1$'s plus $e_2$'s frame flips. If every path of $e_1$ with those flips added is
   rejected by detectors that tick before $q_2$, the pair is rejected.
2. Rule W' (witness). Without $\hat C$ on part of a layer and with linear decoders, every catalyst error in $Q$ is a
   Pauli (a full-layer $\hat C_L$ only negates it) and syndromes add. A fault changes slot $k$ of a check only if alone
   it fires that slot in some path or flips one of its records. So the pair surely fires every slot that one fault
   fires in all its paths and the other never touches, and two such slots on one check reject it. A copy flag that one
   fault fires in all paths rejects the pair unless the other flips that flag's record (a flag is a qubit record, so
   this holds for every fault type).
3. Rule A (residual). For two faults that touch Q only through Paulis or full-layer flips, the catalyst carries
   $\pm(D_f\pm D_g)$ after both contacts until the end. If for both signs it has a nonzero X-check syndrome (it then
   reaches the final readout) or a nonzero syndrome on a check with two readouts after the later contact, the pair is
   rejected.

Counts: there are 1,309,517,076 pairs of distinct faults. Every pair with a Q-free member and linear decoders goes to
`pairs_py.py`. Of the pairs where both faults touch Q or a decoder corrects differently, rule W' rejects 61,762,802,
rule C 3,633,034 and rule A 255,112, and 7,238,706 are left for the engine (2,034,452 of them because a decoder
corrects differently).

### 4.3 Result

| part | how | $A/p^2$ | score bands (dB): $A/p^2$ | $1-F$ |
|---|---|---|---|---|
| pairs with a Q-free member | exact given 16 samples per Q-touching fault | 28.35 | 0-15: 25.83, 15-30: 2.52 | 0.75: 25.23, 1: 3.13 |
| engine pairs | importance sample of 150,000 of the 7,238,706 pairs, 8 seeds, 256 for failing ones | $208\pm8$ | 0-15: 201.1, 15-30: 5.9, 30-45: 1.1 | 0.75: 196.3, 1: 6.5, 0.5: 5.4 |
| total | | $236\pm8$ | none at $\ge45$ dB | infidelity-weighted 178 |

The highest pair score is 20.2 dB among the exhaustive part, 43.1 dB in the engine sample. With a cut of 1.5 fault
units (45 dB) no failing pair is left in either part. The exhaustive part is exact. The engine part is a sample, so
its maximum score is a sampled statement.

Per kept attempt at $p=10^{-3}$: $236\times10^{-6}=2.4\times10^{-4}$ at cut 0.

## 5. Triples of o7c33 SD6 (task 3, score-blind floor)

| family | how | $A/p^3$ all scores | $A/p^3$ at $\ge85$ dB | infidelity |
|---|---|---|---|---|
| class 1, $\hat X_L$ from three X-type catalyst faults with first contacts in t25 to t53 within 12 ticks | 14,222,376 candidates (`code/xl_triples.py`), importance sample 60,000, 8 then 64 seeds | $181.5\pm1.2$ | 92.4 | 0.75: 148.3, 1: 33.3 |
| N1 shape: one Q-touching fault whose only rejection is one check fired in three readouts, two Q-free cancellers | exact over all such triples given 16 samples per Q-touching fault (`code/triples_py.py`) | 86.9 | 13.7 | 7.0 at $\ge85$ dB |
| class 2, stuck control (contact t36 to t53), flag silencer, X-type completion within 12 ticks | 4,927,056 candidates (`code/c2_triples.py`), importance sample 20,000, 128 then 512 seeds | $1.34\pm0.05$ | 0.68 | |

Score-blind floor of o7c33 SD6 from these three families: $A_3\ge 92.4+13.7+0.7=107$, so $107\,p^3=1.1\times10^{-7}$
per kept attempt at $p=10^{-3}$. Section 9 widens class 1 and raises this to $A_3\ge289$ ($2.9\times10^{-7}$ per kept
attempt). These families are not every triple: two Q-touching faults plus one Q-free one other than class 2,
three Q-touching faults other than $\hat X_L$, and three Q-free faults are not enumerated, so 107 is a lower bound on
the score-blind coefficient.

How $A$ moves with the knobs: class 1 grows with the number of minimum-weight $\hat X_L$ supports and with the cube of
the window between the last gate-1 readout and gate 2 (idle faults dominate, $p/8$ each), and $t=d_X$. N1 grows with
the number of boundary catalyst qutrits, the window before gate 2 and the number of fault locations that can flip a
Z-check readout, with a factor $2^{-(c-1)}$ for the signs, and $t=\lceil w/\text{cat\_every}\rceil$ independent of
$d_X$ and the groups. Class 2 carries a factor of about 1/81 from the coset outcome and stays small.

## 6. Cross-check with strat (task 4)

`code/strat_run.py`, o7c33 SD6, $k=2$, locations restricted to the 1,535 catalyst-side ones (all qutrit and hybrid
noise, and qubit noise on column qubits and copies), 2,000,000 shots: 351,860 accepted, 372 failures, none at
$\ge85$ dB (highest 34.4 dB). Implied $A_L=f_2\,e_2(o_L)/p^2=219$, Poisson 95% interval [197, 243], against our 236
over all locations. `code/strat_check.py` traced every one of the 372 failing pairs: 332 are in our engine set and 40
have a Q-free member. None was dropped by a rejection rule. Seven of the 372 have $F=1/2$ (scores 9 to 34 dB, for
example TDEP1 $\hat X$ on qutrit 5 at t48 and TDEP2 on (ancilla 15, qutrit 5) at t68). We did not run $k=3$: at our
score-blind $A_3\approx10^2$ over the same locations, $f_3\approx2\times10^{-7}$ per shot, so the run would need about
$10^8$ shots.

## 7. What is exact and what is sampled

1. Exact: the reduction rules and lemma 1 (proved above and checked seed by seed), the pure-outer pair decoding (all
   key pairs), the pairs with a Q-free member, and the N1-shape triples, all given the 16 engine samples per
   Q-touching fault. A Q-touching fault has many paths (sign choices, OUTX outcomes), so its 16 samples are a Monte
   Carlo estimate of its path distribution, and a pair that needs a rare path of it can be missed.
2. Sampled: the engine pairs (150,000 of 7,238,706, importance sampled by rate product), class 1 and class 2 triples
   (60,000 of 14.2M and 20,000 of 4.9M), and every acceptance-and-failure probability that the engine gives (8 to 512
   seeds, stated per run). Sets that fail with probability below about 1/8 can be missed by the 8-seed first pass.
3. Not done: the pair and triple enumeration for the other five points and for SI1000, $k=3$ strat, the 7-fault outer
   set through the engine.

## 8. Commands

Cluster: `BASE=@QCAT_ROOT@`, `X=$BASE/studies/LADDER/exact`, every run on glaser at nice 10 with
`~/bin/labrun -H glaser -n 1`. Scripts `runs/o7c33_SD6/run3.sh` to `run7.sh`, `code/run8.sh`, `code/run9.sh`,
`runs/run10.sh`, `runs/run11.sh` hold the exact command lines. In order:

1. `g++ -O3 -march=native -std=c++17 -o engine/protosim_x engine/protosim_x.cpp`
2. `python3 code/dec.py fit <pir> <q> <production chunk> runs/f1_<point>.json`, then `code/valdec.py` (reproduces the
   production npz)
3. `python3 code/gen_singles.py <pir> singles.lists singles.idx.json`,
   `engine/protosim_x <pir> multi lists=singles.lists per=4 seed=1 foot=1 recf=1 out=singles.jsonl`, the same with
   `per=16 seed=2` on the faults that touch Q (`code/subset.py`)
4. `STORE=1 python3 code/cands3.py <pir> singles.idx.json c3 singles.jsonl qt16.jsonl`,
   `python3 code/cands4.py <pir> c3.cands3.json c4 singles.jsonl qt16.jsonl`
5. `python3 code/pairs_py.py <pir> 9e-05 <f1> singles.idx.json singles.jsonl qt16.jsonl py`
6. `python3 code/val_lemma.py <pir> singles.idx.json singles.jsonl qt16.jsonl 400 32 val_lemma.json`
7. `SAMPLE=150000 SAMPLE_SEED=13 python3 code/pairs_eng.py <pir> 9e-05 <f1> singles.idx.json c4.cands4.json engs 8 30000 256`
8. `MAXEX=2 python3 code/triples_py.py ... t3`, `python3 code/xl_triples.py <pir> singles.idx.json xl.json 25 53 12 ...`
   then `SAMPLE=60000 ... pairs_eng.py ... xl.json xls 8 30000 64`, `python3 code/c2_triples.py <pir> c3.cands3.json
   c2t.json 36 53 12 ...` then `SAMPLE=20000 ... pairs_eng.py ... c2t.json c2ts 128 10000 512`
9. `python3 code/mklocs.py <pir> catlocs.txt`, `python3 code/strat_run.py <pir> 9e-05 <f1> catlocs.txt 2 2000000 31
   s2cat 85`, `python3 code/strat_check.py s2cat.strat.json singles.idx.json c4.cands4.json singles.sig.json`
10. `python3 code/ub_o7c33.py <pir> 9e-05 <f1> ub.json 512`, `bash code/run_points.sh` (ub_point.py, mine.py,
    minimize.py per point), `python3 code/stimdist.py <pir> 9e-05 stimdist.json`
11. local summary: `python exact/code/analyze_o7.py res/o7c33_SD6` (writes `analysis.json`)

## 9. The six kept failures of o7c33 SD6 at cut $u\ge2$ (follow-up)

`code/six.py` finds them in the production npz files, replays each chunk with the production engine and seed and
`logf=1` (same shots, now with fault lists) and decodes as t60t does. All six reproduce exactly (F, gX, gZ).
`code/six_min.py` then deletes faults greedily (private engine, 128 seeds per test, final sets with 1024 seeds, engine
seeds 500178 to 500263), once keeping any failure and once keeping a failure at score $\ge$ the $u=2$ cut.

| $p$, chunk, shot | prod. $1-F$, $g$ | minimal set keeping $u\ge2$ | weight | acc-and-fail (at $u\ge2$) | scores alone | class |
|---|---|---|---|---|---|---|
| 5e-4, s200998, 42640 | 0.75, 94.4 | $\hat X^2\hat Z^2$ on qutrit 0 at t36, $\hat X$ on qutrit 2 at t44, $\hat X\hat Z^2$ on qutrit 1 at t48 (idle) | 3 | 0.51 (0.51) | 90.0, 94.4 | class 1 split across the last gate-1 layer, with Z parts that close to a Z check in the accepted branch |
| 1e-3, s200020, 68758 | 1, 73.1 | $\hat Z$ on qutrit 6 at t48, TZERR on X-check ancilla 21 at t55, $\hat Z^2$ on qutrit 6 at t72 | 3 | 0.13 (0.07) | 73.1, 19.6 | new: Z-type catalyst error over gate-2 layers 0 to 5, one mask, removed before layer 6. It measures the parity of 6 columns and the decoder completes it to $\bar Z$ |
| 2e-3, s200597, 61080 | 1, 54.1 | five outer qubit faults with Z parts, t49 to t58 | 5 | 1.0 (1.0) | 54.1 | outer code, Z sector ($\lceil(7+2)/2\rceil=5$). Four of them fail at 19 dB |
| 2e-3, s200616, 74081 | 0.75, 58.6 | X on column qubit 10 at t9, X on column qubit 17 at t21, X on column qubit 24 and copy 99 at t59 | 3 | 1.0 (1.0) | 58.6 | column-X triple (outer X sector with control flips). The last two alone fail at 9.4 dB |
| 2e-3, s200632, 25815 | 1, 57.6 | six outer qubit faults (greedy, a 5-subset may exist) | 6 | 1.0 (1.0) | 57.6 | outer code, Z sector. Four fail at 0.8 dB |
| 3e-3, s200635, 9655 | 0.75, 75.0 | $\hat X$ on qutrit 5 at t37, HDEP2 at t39 ($Z$ on column qubit 45, $\hat X^2$ on qutrit 4), $\hat X$ on qutrit 6 at t55 | 3 | 0.25 (0.13) | 31 to 78 | class 1 split across the last gate-1 layer and the first gate-2 layers |

Two of the four weight-3 failures are class 1, but outside the family we enumerated in section 5 (X-type faults only,
first contacts in t25 to t53 within 12 ticks): one has faults with Z parts, the other spans 18 ticks. One is a new
Z-type transient class and one is a column-X triple. The two weight-5 and 6 failures are the outer code, which matters
only at high $p$.

General class 1 (`code/xl2_sample.py`). We widened the class-1 family to Pauli faults with any Z part (the Z parts
must close to a Z-check combination in the same signs that close the X parts to $\pm\hat X_L$), first contacts in t25
to t66 and within 24 ticks. The candidate weight is $\sum\prod r_f=11{,}784\,p^3$ (3.2M pairs with a completion). An
importance sample of 40,000 triples (8 engine seeds, 64 for failing ones, seeds 500300 to 500303) gives, per $p^3$ and
with the decoder at $10^{-3}$:

| score cut | all | $\ge45$ dB | $\ge54$ | $\ge60$ ($u=2$ at $10^{-3}$) | $\ge66$ | $\ge85$ |
|---|---|---|---|---|---|---|
| $A$ | $1190\pm11$ | $734\pm9$ | $605\pm9$ | $559\pm8$ | $488\pm8$ | $275\pm6$ |

Output errors: $1-F=0.75$ for 937 of the 1190, 1 for 248. This replaces the narrow class-1 numbers of section 5 (181.5
all, 92.4 at $\ge85$ dB), so the score-blind floor of o7c33 SD6 is now $A_3\ge275+13.7+0.7\approx289$, which is
$2.9\times10^{-7}$ per kept attempt at $10^{-3}$. It is still a lower bound (window, span, 8-seed first pass).

Check against the data: at the $u\ge2$ cuts the kept attempts are 4.5M (5e-4), 1.53M (1e-3), 0.31M (2e-3) and 13k
(3e-3). With $A=488$, 559, 605 and 666 at the matching dB cuts the general class 1 predicts about 0.27, 0.86, 1.48 and
0.23 failures, 2.8 in all, against 2 class-1 failures seen (4 weight-3 failures in all). The Z-type transient and the
column-X triple are not enumerated, so their share is not in this number.
