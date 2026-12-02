# Fault tolerant hand-off of sets 1 and 2 into a 15 x 15 surface code, agent G12

The code lives in `@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/src`, the circuits in `circ/`, the validation logs in
`validate/` and the outputs `<design>.<noise>.<p>.s<seed>.npz` in this folder. The outputs of the first decoder stay in
`old_decoder/` for the record.

## 1. What the hand-off does

The pass leaves the magic state in its source code: Shor $[[49,1,7]]$ for set 1, logical qubit 1 of the bivariate
bicycle code $[[42,6,6]]$ for sets 2a and 2b. We move it into a 15 x 15 rotated surface code by one-bit
teleportation. We measure $\bar Z_{\rm src}\bar Z_{\rm surf}$ $r$ times with Shor-style cats, read $\bar X_{\rm src}$
destructively and apply $X^{\mu}Z^{\xi}$ to the surface code. The hand-off starts on the first tick after the
pass's catalyst readout. It takes the place of the pass's noiseless final round, so no ideal round remains between the
pass and the surface code. Only the readout of the surface code at the very end is ideal.

We simulate each pass shot exactly. The engine record gives the logical state $\psi$ and the Pauli frame
$(f_x, f_z)$ on the source data after the last noisy tick, and stim continues the shot through the hand-off with its
own noise, as section 7 explains.

## 2. Codes and the operators we measure

Set 2 uses bb42m0 with checks $h_a$, $a = 0,\dots,20$, the rows of $H$, weight 8, and $H_X = H_Z = H$:
$$\bar Z_{\rm src} = Z_9 Z_{10} Z_{11} Z_{33} Z_{34} Z_{35},\qquad
\bar X_{\rm src} = X_1 X_3 X_8 X_{11} X_{12} X_{16} X_{23}.$$
Set 1 uses shor_49 with blocks $B_b = \{7b,\dots,7b+6\}$:
$$\bar Z_{\rm src} = Z_0 Z_7 Z_{14} Z_{21} Z_{28} Z_{35} Z_{42},\qquad \bar X_{\rm src} = X_0X_1\cdots X_6,$$
with Z checks $Z_{7b+i}Z_{7b+i+1}$ and X checks $X^{\otimes 7}_{B_b}X^{\otimes 7}_{B_{b+1}}$.
The target is gadgets/outer.surface_code(15) with data $(i,j)$, $0\le i,j\le 14$, and 112 X and 112 Z plaquettes:
$$\bar Z_{\rm surf} = \prod_{i=0}^{14} Z_{(i,7)},\qquad \bar X_{\rm surf} = \prod_{j=0}^{14} X_{(0,j)}.$$

## 3. Circuit

We use $r = d_{\rm eff}$ repetitions, 3 for set 1, 6 for set 2a and 5 for set 2b, as section 4 explains. Ticks are
protosim IR ticks, compiled to SI1000 or SD6 by core/ir.py with the pass's own settings.

1. At tick 0 the 225 target data get RX and the source Z-check ancillas reset.
2. $R_0$ is one round of the source Z checks $\prod_{q\in h_a}Z_q$ with the pass's schedule, measured at tick $A_1$. BB has
   21 checks in 8 CX slots, Shor 42 checks in 2 slots.
3. Repetition $j = 1,\dots,r$ starts at tick $A_j$ with a verified cat
   $|{\rm GHZ}_N\rangle = (|0\rangle^{\otimes N}+|1\rangle^{\otimes N})/\sqrt2$ on $N = |\bar Z_{\rm src}| + 15$ qubits,
   21 or 22, one CZ from every cat qubit to its data qubit, MX of every cat qubit one tick later. The parity $\mu_j$ of
   the $N$ outcomes is the eigenvalue of $\bar Z_{\rm src}\bar Z_{\rm surf}$, for set 2
   $$Z_9 Z_{10} Z_{11} Z_{33} Z_{34} Z_{35}\prod_{i=0}^{14} Z_{(i,7)}.$$
   For $j < r$, between $A_j$ and $A_{j+1}$, the source runs one round $R_j$ of its Z checks and the target one full
   round $T_j$ of its 224 checks. $A_{j+1} = A_j + 10$ for set 2 and $A_j + 6$ for set 1.
4. After the last CZ, every source data qubit is read by MX. The parity on ${\rm supp}\,\bar X_{\rm src}$ is $\xi$, the
   eigenvalue of $\bar X_{\rm src}$. The parities on $h_a$ recompute $\prod_{q\in h_a}X_q$.
5. The protocol applies the frame $\bar X_{\rm surf}^{\mu}\bar Z_{\rm surf}^{\xi}$ in software, with $\mu = \mu_1$.
6. Five noisy rounds of the target, then a noiseless MPP readout of every target check and of
   $Z_R\bar Z_{\rm surf}$ and $X_R\bar X_{\rm surf}$. $R$ is a noiseless reference qubit of the simulation that a
   noiseless prefix entangles with the source logical qubit.

Sizes, with one cat register in the main circuit and the cats delivered by an offline factory:

| design | $r$ | cat checks | peak qubits | ticks | SI1000 sub-ticks | qubit-ticks SI1000 / SD6 | factory qubits, qubit-ticks SI1000 / SD6 |
|---|---|---|---|---|---|---|---|
| set 2b, s2k | 5 | 6 | 533 | 81 | 141 | 64968 / 37307 | 27, 777 / 426 |
| set 2a, s2qj | 6 | 7 | 533 | 91 | 159 | 74023 / 42469 | 28, 805 / 441 |
| set 1 | 3 | 1 | 562 | 47 | 89 | 40889 / 21620 | 23, 712 / 390 |

## 4. Choice of $r$

The pass reaches fault distance $d_{\rm eff} = \min(d_X^{\rm cat}, d_{\rm out})$. Here $d_X^{\rm cat}$ is the number of
catalyst faults that form an $\hat X_L$, the catalyst error that no check sees, and $d_{\rm out}$ is the distance of the
outer code. The code-set section of final_v9.tex and Table 1 of the paper draft give $d_X^{\rm cat} = 3$ for the
colour code $[[7,1,3]]_3$ of set 1, 6 for $[[19,1,6]]_3$ of set 2a and 5 for the $5\times3$ qutrit surface code of
set 2b. With $d_{\rm out} = 7$ for Shor and 6 for BB we get $d_{\rm eff} = 3$, 6 and 5.

One readout fault flips one $\mu_j$. We accept a shot only if the $r$ parities agree, up to the column crossings the
target decoder finds between two CZs, so a wrong $\mu$ that passes needs a fault in every repetition. Hence
$r = d_{\rm eff}$ is the smallest choice that keeps the pass's distance. Majority voting would need
$r \ge 2d_{\rm eff}-1$. The prefactor of this path is large, though, and section 11 shows that set 1 gains from a
larger $r$.

## 5. Cats

We prepare each cat with a two-arm CX chain from a root at chain position 10 for BB and 11 for Shor. The source
qubits sit at chain positions $\{0,4,8,12,16,20\}$ for BB and $\{0,4,7,11,14,18,21\}$ for Shor, and the target qubits
fill the runs between them in column order. The verification measures parities $Z_iZ_j$ on disjoint pairs, one
ancilla each, in two CX ticks:

* bb5 for set 2b, $D = 5$: $(0,18),(2,8),(4,14),(5,12),(6,17),(10,20)$
* bb6 for set 2a, $D = 6$: $(0,9),(3,16),(4,18),(6,12),(7,17),(8,14),(11,20)$
* shor3 for set 1, $D = 3$: $(5,20)$

A cat whose verification fires is discarded by its factory and the shot goes on with the next cat. This is the
convention protosim uses for its verified Steane ancillas, and the simulator samples it exactly by rejection sampling
of the independent factory circuit. A cat survives verification with probability 0.99 at $p = 10^{-4}$, 0.93 at
$5\times10^{-4}$ and 0.80 to 0.87 at $10^{-3}$.

Bound. Write a bit-flip pattern of a cat with $b \le 7$ of its 15 target qubits flipped. It puts $Z$ on $a$ qubits of
${\rm supp}\,\bar Z_{\rm src}$ and on $b$ qubits of the target column. A Z-type output error needs a source logical,
which takes $\sum_i a_i$ plus other faults to reach $d_{\rm src} = |\bar Z_{\rm src}|$, or a target logical, which
takes $\sum_i b_i$ plus other faults to reach 8. The sums run over the cats of all $r$ repetitions, and the source
parts of two cats can cancel at no cost. So fewer than $D$ faults give no Z-type output error if, over all multisets
$\{k_i \ge 1\}$ with $\sum_i k_i \le D-1$,
$$\sum_i \big(v_A(k_i) - k_i\big) \le d_{\rm src} - D \qquad\text{and}\qquad \sum_i \big(v_B(k_i) - k_i\big) \le 8 - D,$$
where $v_A(k)$ and $v_B(k)$ are the largest $a$ and $b$ of a pattern whose cheapest fault set that passes the
verification has $k$ faults.

Check. catcheck.py builds the factory circuit with the protosim noise model, takes every distinct fault mechanism of
stim's error model, enumerates every combination of at most $D-1$ of them with zero verification syndrome by meet in
the middle, and solves the two sums exactly as a knapsack. Under SI1000 and SD6 alike:

| cat | $D$ | combinations | $v_A$ for $k=1,2,\dots$ | $v_B$ for $k=1,2,\dots$ | source excess, allowed | target excess, allowed |
|---|---|---|---|---|---|---|
| bb5 | 5 | 110,023 | 1, 2, 3, 4 | 1, 2, 4, 7 | 0, 1 | 3, 3 |
| bb6 | 6 | 1,038,877 | 1, 2, 3, 4, 5 | 1, 3, 4, 6, 7 | 0, 0 | 2, 2 |
| shor3 | 3 | 1,053 | 2, 5 | 3, 7 | 3, 4 | 5, 5 |

With one check removed the bound fails for bb6, and the check $(8,17)$ we first chose for shor3 fails it with a
target excess of 8. bb5 with five checks still passes, and we keep six for margin.

Correction to the first version. There we checked each cat alone against $a\le k$ and $b\le a+k$. That rule misses
two cats whose source parts cancel, so we replaced it by the bound above and changed the shor3 check.

## 6. Fault distance

X-type output error. Let $t_j$ be the parity of X faults on the target column in interval $j$, between $CZ_j$ and
$CZ_{j+1}$, and $t_{\rm post}$ after $CZ_r$. Let $s_j$ and $s_{\rm pre}$ be the same for X faults on
${\rm supp}\,\bar Z_{\rm src}$, and $\kappa_k$ the parity of faults that flip $\mu_k$ inside cat $k$, its phase and
readout faults. The cat parities are
$${\rm CAT}_{j+1} = \mu_j\oplus\mu_{j+1} = t_j\oplus s_j\oplus\kappa_j\oplus\kappa_{j+1}.$$
An X fault on a column qubit between two CZs is both a target error, which the target's Z checks see, and a flip of
the later $\mu$. Section 10 shows that a decoder which ignores this fails on two faults. Our target decoder labels
every column crossing with its interval, and the better rule accepts a shot only if its labels $c_j$ equal the measured
${\rm CAT}_{j+1}$. With $c_{\rm post}$ the decoder's crossings after $CZ_r$, the output's X error is then
$$a = (t_{\rm post}\oplus c_{\rm post})\oplus\kappa_r\oplus s_{\rm pre}\oplus\textstyle\sum_j s_j .$$
Each term needs $r$ faults or a failure of the 15 x 15 code. $\kappa_r$ alone fires ${\rm CAT}_r$, and hiding it takes
one more fault in every earlier interval. A source crossing in interval $j$ fires the source rounds
$R_{j+1},\dots,R_{r-1}$ and ${\rm CAT}_{j+1}$, and hiding both again takes a fault per interval. A crossing after
$CZ_r$ that the decoder misses needs a target logical, or a misplaced crossing whose label mismatch the cat chain must
absorb, one fault per interval. The simple rule requires ${\rm CAT} = 0$ and $c = 0$, a subset of the better rule's
shots. X faults on the source before $R_0$ are final-window faults of the pass, which $R_0$ sees the way the ideal
round would. A wrong final round for the pass decoder needs the same measurement fault in all $r$ source rounds.

Z-type output error. The readout recomputes the source X checks, and they must equal the pass's last noisy round. A
readout fault is a data Z fault in front of an ideal readout. So hand-off Z faults on the source, including the hooks
of the Z-check ancillas and the cats' source parts, are either rejected or are, for the pass decoder, final-window
faults of the pass. The hand-off's Z-check rounds use the pass's schedule, so their hooks are the patterns of the
pass's own last round. Cat bit flips obey section 5.

The surface code's own failures need at least 8 faults at gap 0.

Prefactor of the cat-parity path. The path keeps the distance but carries a large prefactor. A cat flips its parity
with probability $p_\kappa$ of about $150p$, mostly from idle faults during the chain and the verification and from
the 21 or 22 readouts, and the path fails with probability about $p_\kappa^{\,r}$. For set 1 at $r = 3$ this is about
$3\times10^{-6}$ at $p = 10^{-4}$, and section 11 shows these failures in production. For $r = 5$ and 6 the path
stays below $10^{-9}$ at $p = 10^{-4}$.

## 7. Exact composition

* m_last. The FINAL detector of every outer check $s$ in the pass PIR compares the noiseless ideal round with the last
  noisy round. The ideal record is ${\rm synd}_s(f_x, f_z)$. The engine's trace mode confirms it on 60 shots with
  random faults, 2,700 records and 0 mismatches. So $m_{\rm last}(s) = D_{\rm final}(s)\oplus{\rm synd}_s(f_x,f_z)$ is exact.
* The hand-off's first measurement of each source check is a stim detector on its own record. For the Z checks it is
  $R_0$, for the X checks the readout. The simulator adds $m_{\rm last}(s)$ per shot, which gives
  $D'(s) = D_{\rm final}(s)\oplus\text{hand-off noise}$.
* SI1000 junction. In the pass PIR the compiler cancelled the pass's last H on 18 BB data qubits against the ideal
  round's first H. $R_0$ starts with Z-check CZs, so in the composed circuit that last H runs. We add its gate noise,
  $p/10$ depolarizing, on those qubits at the start. SD6 and set 1 need nothing.
* Logical error of the output: $a = o_0\oplus\hat a_{\rm surf}\oplus\hat a_{\rm pass}$ and
  $b = o_1\oplus\hat b_{\rm surf}\oplus\hat b_{\rm pass}$. Here $o_0, o_1$ are the observable flips of the stim shot,
  which include $\bar z\cdot f_x$ and $\bar x\cdot f_z$ of the injected frame, $\hat a_{\rm surf}, \hat b_{\rm surf}$
  the matching predictions and $\hat a_{\rm pass}, \hat b_{\rm pass}$ the pass decoder's. Then
  $F = $ post.decoders.fidelity$(\psi, a, b)$.

## 8. Decoding rules, acceptance and volume

* Surface code. Pymatching on stim's error model of the hand-off with the complementary gap of post/mirror.py, which
  moves the observable onto boundary edges. Mechanisms that touch a source detector are left out. The cat parities
  are projected out, and in the Z sector each edge keeps the cat parities it flips as labels. Edges with the same
  detectors and observable merge and keep the label of their most likely member. The decoder returns, per shot, the
  prediction, the gap and the labels $c_j$ of the lighter matching. An X fault just before or just after a CZ gives the
  same target syndrome with different labels, so one of the two always fails the label check. Such merged
  members carry 0.3% of the shots at $p=10^{-4}$ and 3.3% at $5\times10^{-4}$.
* Gap of the Z sector. On the full graph a crossing between two CZs and the two round-1 measurement faults next to it
  form a three-fault path to the other class, which the label check would reject. Where the labels are zero we
  therefore take the gap on the graph without those crossings and cap it by $W_\kappa$, the weight of flipping every
  $\mu_k$ by cat faults, the cheapest undetectable X-type logical of the hand-off. Elsewhere we keep the full graph's
  gap, which is lower. The cap is the floor of every shot's score, for example 65 dB under SD6 at $10^{-4}$. The decoder
  model's cats lack the factory's verification ticks, so $W_\kappa$ overestimates the weight by about a factor
  2 in $p_\kappa$ per cat.
* simple, the spec's rule. Strict post-selection on every source-side and cat detector, namely $D' = 0$, $R_j$ vs
  $R_{j-1}$ and $\mu_j$ vs $\mu_{j+1}$, and no target crossing between two CZs, $c = 0$. The pass decode is the stored
  one where $D_{\rm final} = 0$, else the pass is re-decoded with a zero final round.
* better, the main result. Strict on $R_j$ vs $R_{j-1}$ and on $D'_X$, the readout's X checks. $D'_Z$, the comparison of
  $R_0$ with $m_{\rm last}$, is the pass decoder's final Z round, and we re-decode the X sector of the pass with
  post/bbpass.py and its production settings where $D'_Z \ne D_{\rm final,Z}$. The cat parities must equal the target
  decoder's labels, so a single X fault on the target column between two CZs is corrected instead of rejected. The Z
  sector stays strict because the Z-check ancillas put hooks on the source that only the readout sees. With the Z
  sector decoded, the single-fault test failed on one hook for s2k SD6 and s2qj SI1000. For set 1 the strict pass has
  no decoder, so the better rule keeps $D'_Z = 0$ and differs from the simple rule only in the cat check.
* Acceptance score. ${\rm est} = {\rm est}_{\rm pass} + 0.75\,q(g_X) + q(g_Z)$ with $q(g) = 1/(1+10^{g/10})$ and
  ${\rm est}_{\rm pass}$ the production score of load_points.load_bb, 0 for the strict set 1.
* Volume. We follow the paper. Every live qubit counts in every compiled tick, a round is 11 ticks under SI1000 and
  6 under SD6, and an attempt stops counting at its first rejecting event. The pass costs its expected volume per
  attempt, from s2/prod `*.jsonl.vol.json` for 2b and `*.jsonl.volf.json` with factories for 2a, and from
  src/passvol.py for set 1, which takes the engine's abort ticks, the first fired detector of every completed shot and
  the Steane factories. The hand-off counts its main circuit up to the rule's first rejecting event and each cat it
  consumed, at the factory's qubit-ticks divided by its yield. Under the simple rule the source rounds, the cat
  parities and $D'$ reject when they fire. Under the better rule the source rounds reject when they fire, and $D'_X$
  and the label check reject at the end. The volume per accepted output is the total over all $N_{\rm total}$
  attempts divided by the number accepted at the cut.

## 9. Validation

Logs: `validate/val_deff.log`, `validate/val_v3.log`, `validate/catcheck_deff.log`.

* (a) Noiseless transfer. stim TableauSimulator, the source in a Bell pair with $R$, random Pauli frames, random
  outcomes, the protocol's frame update applied. In every trial $\langle Z_R\bar Z_{\rm surf}\rangle =
  \langle X_R\bar X_{\rm surf}\rangle = +1$ after the predicted correction, every target check is a stabilizer and the
  detectors match ${\rm synd}(f_x,f_z)$. 12 trials for each of s2k, s2qj and set 1 under SI1000 and SD6, 0 failures.
  A Bell pair is transferred, so every $\psi$ is.
* (b) Exhaustive single faults, with the final decoder. Every mechanism of the hand-off's error model and every single
  factory fault that passes verification, injected at each repetition. 0 failures under both rules for all six
  designs:

  | design | hand-off classes | cat classes x $r$ | simple: rejected, corrected | better: rejected, corrected, of which by the pass decoder |
  |---|---|---|---|---|
  | s2k SI1000, SD6 | 46,383 | 43 x 5 | 6,854, 39,744 | 6,338, 40,260, 42 |
  | s2qj SI1000, SD6 | 52,229 | 43 x 6 | 8,280, 44,207 | 7,606, 44,881, 42 |
  | set 1 SI1000, SD6 | 31,972 | 53 x 3 | 1,313, 30,818 | 1,155, 30,976, 0 |

* (c) F identity on the no-growth shots. With the hand-off's noise off, the composed shot reproduces the pass's stored
  fidelity. The largest $|F - F_{\rm pass}|$ is 0 on the 34,126 shots of s2k SI1000 $5\times10^{-4}$ and the 6,001 of
  s2qj SD6 $10^{-3}$, and $3\times10^{-16}$ on 17,678 and 13,994 strict set-1 shots at $10^{-4}$.
* (d) Cats, as section 5 reports.
* (e) Pairs of faults around the target column, val_pairs.py. A pair passes the source detectors only if its two
  members have the same strict source signature, so its source part cancels. We decode explicitly every pair inside a
  non-empty source signature, every pair of a risky fault with a fault on a cat parity or next to the column or
  another risky fault, and a sample of near pairs. A risky fault is one that a single fault cannot get through, either
  rejected alone or wrong alone. Every other pair decodes as the union of its two members, so the members alone decide
  it, and we count the pairs whose members would make it fail. PAIRS_RESULTS

## 10. What the first production run showed

The first run used a target decoder that left out every mechanism touching a cat parity. That removes the column
edges of the Z sector between $CZ_1$ and $CZ_r$. All single faults passed, but two X faults on the column in one
interval leave every cat parity unchanged and give two crossings that the decoder could only route through other
rounds. It then picked one crossing and not the other. In the 24 set-2 chunks, 8 accepted shots failed under the
simple rule and 10 under the better rule where the pass alone was right, 3 of them in 42,662 accepted shots of s2k SD6
at $10^{-4}$. Each had 4 to 24 Z-sector detection events and a target gap of 24 to 85 dB, and the decoder's own gaps
predicted 0.7 such failures over all chunks. The first set-1 run at $10^{-4}$ under SI1000 lost 116 of 1.34 million
accepted shots the same way. We archived those outputs in `old_decoder/`, rebuilt the decoder with the labels of
section 8 and reran every chunk.

## 11. Production results

We ran every decoded pass chunk of set 2 in s2/prod, $10^5$ attempts per point and $2\times10^5$ at $10^{-3}$, and
$4\times10^6$ new set-1 attempts per point. In the table, $k$ counts the accepted shots with $1-F>10^{-6}$, and with
$k=0$ the entry is the 90% upper limit $2.303/N_{\rm acc}$. The volume is in qubit-rounds per accepted output and
includes the pass, its factories, the hand-off and its cats. The pass rows give the pass alone on the same attempts,
ending with its ideal round. Yields of 10% or 1% that a rule does not reach show a dash. `validate/summary_main.json`
holds every number, and `validate/table_main.md` this table.

| set | noise | $p$ | rule | $N_{\rm total}$ | accepted | yield | $P$ at the loosest cut | volume | $P$ at yield 10% | volume | $P$ at yield 1% | volume |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | SD6 | 1e-05 | better | 4000000 | 3537909 | 0.884 | < 6.5e-07, k=0 | 7.5e+03 | < 5.8e-06, k=0 | 6.6e+04 | < 5.8e-05, k=0 | 6.6e+05 |
| 1 | SD6 | 1e-05 | simple | 4000000 | 3536589 | 0.884 | < 6.5e-07, k=0 | 7.4e+03 | < 5.8e-06, k=0 | 6.6e+04 | < 5.8e-05, k=0 | 6.6e+05 |
| 1 | SD6 | 1e-05 | pass | 4000000 | 3603925 | 0.901 | < 6.4e-07, k=0 | 3.6e+03 | < 5.8e-06, k=0 | 3.2e+04 | < 5.8e-05, k=0 | 3.2e+05 |
| 1 | SD6 | 0.0001 | better | 4000000 | 1171154 | 0.293 | 2.6e-06, k=4 | 1.4e+04 | < 5.8e-06, k=0 | 4e+04 | < 5.8e-05, k=0 | 4e+05 |
| 1 | SD6 | 0.0001 | simple | 4000000 | 1166810 | 0.292 | 2.6e-06, k=4 | 1.4e+04 | < 5.8e-06, k=0 | 4e+04 | < 5.8e-05, k=0 | 4e+05 |
| 1 | SD6 | 0.0001 | pass | 4000000 | 1409368 | 0.352 | < 1.6e-06, k=0 | 7.9e+03 | < 5.8e-06, k=0 | 2.8e+04 | < 5.8e-05, k=0 | 2.8e+05 |
| 1 | SD6 | 0.0003 | better | 4000000 | 102185 | 0.0255 | 5.9e-05, k=8 | 9.6e+04 | - | - | 5.6e-05, k=3 | 2.4e+05 |
| 1 | SD6 | 0.0003 | simple | 4000000 | 101024 | 0.0253 | 5.9e-05, k=8 | 9.6e+04 | - | - | 5.6e-05, k=3 | 2.4e+05 |
| 1 | SD6 | 0.0003 | pass | 4000000 | 177680 | 0.0444 | < 1.3e-05, k=0 | 5.2e+04 | - | - | < 5.8e-05, k=0 | 2.3e+05 |
| 1 | SI1000 | 1e-05 | better | 4000000 | 3588673 | 0.897 | < 6.4e-07, k=0 | 7.3e+03 | < 5.8e-06, k=0 | 6.6e+04 | < 5.8e-05, k=0 | 6.6e+05 |
| 1 | SI1000 | 1e-05 | simple | 4000000 | 3586873 | 0.897 | < 6.4e-07, k=0 | 7.3e+03 | < 5.8e-06, k=0 | 6.5e+04 | < 5.8e-05, k=0 | 6.5e+05 |
| 1 | SI1000 | 1e-05 | pass | 4000000 | 3689860 | 0.922 | < 6.2e-07, k=0 | 3.3e+03 | < 5.8e-06, k=0 | 3e+04 | < 5.8e-05, k=0 | 3e+05 |
| 1 | SI1000 | 0.0001 | better | 4000000 | 1350663 | 0.338 | 5.6e-06, k=10 | 1.2e+04 | 3.8e-06, k=2 | 4e+04 | < 5.8e-05, k=0 | 4e+05 |
| 1 | SI1000 | 0.0001 | simple | 4000000 | 1343730 | 0.336 | 5.6e-06, k=10 | 1.2e+04 | 3.8e-06, k=2 | 3.9e+04 | < 5.8e-05, k=0 | 3.9e+05 |
| 1 | SI1000 | 0.0001 | pass | 4000000 | 1781808 | 0.445 | < 1.3e-06, k=0 | 5.5e+03 | < 5.8e-06, k=0 | 2.5e+04 | < 5.8e-05, k=0 | 2.5e+05 |
| 1 | SI1000 | 0.0003 | better | 4000000 | 154519 | 0.0386 | 2.3e-04, k=48 | 5.2e+04 | - | - | 1.9e-04, k=10 | 2e+05 |
| 1 | SI1000 | 0.0003 | simple | 4000000 | 152175 | 0.038 | 1.9e-04, k=39 | 5.2e+04 | - | - | 1.5e-04, k=8 | 2e+05 |
| 1 | SI1000 | 0.0003 | pass | 4000000 | 353743 | 0.0884 | < 6.5e-06, k=0 | 2e+04 | - | - | < 5.8e-05, k=0 | 1.8e+05 |
| 2a | SD6 | 1e-05 | better | 100000 | 91905 | 0.919 | < 2.5e-05, k=0 | 1.5e+04 | < 2.3e-04, k=0 | 1.4e+05 | < 2.3e-03, k=0 | 1.4e+06 |
| 2a | SD6 | 1e-05 | simple | 100000 | 90956 | 0.91 | < 2.5e-05, k=0 | 1.5e+04 | < 2.3e-04, k=0 | 1.4e+05 | < 2.3e-03, k=0 | 1.4e+06 |
| 2a | SD6 | 1e-05 | pass | 100000 | 96556 | 0.966 | < 2.4e-05, k=0 | 7.1e+03 | < 2.3e-04, k=0 | 6.9e+04 | < 2.3e-03, k=0 | 6.9e+05 |
| 2a | SD6 | 3e-05 | better | 100000 | 77216 | 0.772 | < 3.0e-05, k=0 | 1.7e+04 | < 2.3e-04, k=0 | 1.3e+05 | < 2.3e-03, k=0 | 1.3e+06 |
| 2a | SD6 | 3e-05 | simple | 100000 | 74933 | 0.749 | < 3.1e-05, k=0 | 1.7e+04 | < 2.3e-04, k=0 | 1.3e+05 | < 2.3e-03, k=0 | 1.3e+06 |
| 2a | SD6 | 3e-05 | pass | 100000 | 90009 | 0.9 | < 2.6e-05, k=0 | 7.7e+03 | < 2.3e-04, k=0 | 6.9e+04 | < 2.3e-03, k=0 | 6.9e+05 |
| 2a | SD6 | 0.0001 | better | 100000 | 42630 | 0.426 | < 5.4e-05, k=0 | 2.7e+04 | < 2.3e-04, k=0 | 1.2e+05 | < 2.3e-03, k=0 | 1.2e+06 |
| 2a | SD6 | 0.0001 | simple | 100000 | 38581 | 0.386 | < 6.0e-05, k=0 | 2.8e+04 | < 2.3e-04, k=0 | 1.1e+05 | < 2.3e-03, k=0 | 1.1e+06 |
| 2a | SD6 | 0.0001 | pass | 100000 | 70350 | 0.704 | < 3.3e-05, k=0 | 1e+04 | < 2.3e-04, k=0 | 7.1e+04 | < 2.3e-03, k=0 | 7.1e+05 |
| 2a | SD6 | 0.0003 | better | 100000 | 7667 | 0.0767 | 2.6e-04, k=2 | 1.2e+05 | - | - | < 2.3e-03, k=0 | 9.4e+05 |
| 2a | SD6 | 0.0003 | simple | 100000 | 5703 | 0.057 | 3.5e-04, k=2 | 1.5e+05 | - | - | < 2.3e-03, k=0 | 8.8e+05 |
| 2a | SD6 | 0.0003 | pass | 100000 | 34122 | 0.341 | 3.2e-04, k=11 | 2.3e+04 | < 2.3e-04, k=0 | 7.7e+04 | < 2.3e-03, k=0 | 7.7e+05 |
| 2a | SD6 | 0.0005 | better | 100000 | 1395 | 0.014 | 1.4e-03, k=2 | 6.6e+05 | - | - | < 2.3e-03, k=0 | 9.2e+05 |
| 2a | SD6 | 0.0005 | simple | 100000 | 833 | 0.00833 | 1.2e-03, k=1 | 1.1e+06 | - | - | - | - |
| 2a | SD6 | 0.0005 | pass | 100000 | 16135 | 0.161 | 1.4e-03, k=24 | 5.3e+04 | < 2.3e-04, k=0 | 8.5e+04 | < 2.3e-03, k=0 | 8.5e+05 |
| 2a | SD6 | 0.001 | better | 200000 | 35 | 0.000175 | < 6.6e-02, k=0 | 6.5e+07 | - | - | - | - |
| 2a | SD6 | 0.001 | simple | 200000 | 14 | 7e-05 | < 1.6e-01, k=0 | 1.6e+08 | - | - | - | - |
| 2a | SD6 | 0.001 | pass | 200000 | 4310 | 0.0215 | 5.0e-03, k=23 | 5.3e+05 | - | - | < 1.2e-03, k=0 | 1.1e+06 |
| 2a | SI1000 | 1e-05 | better | 100000 | 91747 | 0.917 | < 2.5e-05, k=0 | 1.4e+04 | < 2.3e-04, k=0 | 1.3e+05 | < 2.3e-03, k=0 | 1.3e+06 |
| 2a | SI1000 | 1e-05 | simple | 100000 | 91148 | 0.911 | < 2.5e-05, k=0 | 1.4e+04 | < 2.3e-04, k=0 | 1.3e+05 | < 2.3e-03, k=0 | 1.3e+06 |
| 2a | SI1000 | 1e-05 | pass | 100000 | 96733 | 0.967 | < 2.4e-05, k=0 | 6.5e+03 | < 2.3e-04, k=0 | 6.3e+04 | < 2.3e-03, k=0 | 6.3e+05 |
| 2a | SI1000 | 3e-05 | better | 100000 | 77544 | 0.775 | < 3.0e-05, k=0 | 1.6e+04 | < 2.3e-04, k=0 | 1.2e+05 | < 2.3e-03, k=0 | 1.2e+06 |
| 2a | SI1000 | 3e-05 | simple | 100000 | 76087 | 0.761 | < 3.0e-05, k=0 | 1.6e+04 | < 2.3e-04, k=0 | 1.2e+05 | < 2.3e-03, k=0 | 1.2e+06 |
| 2a | SI1000 | 3e-05 | pass | 100000 | 90645 | 0.906 | < 2.5e-05, k=0 | 7e+03 | < 2.3e-04, k=0 | 6.3e+04 | < 2.3e-03, k=0 | 6.3e+05 |
| 2a | SI1000 | 0.0001 | better | 100000 | 42672 | 0.427 | < 5.4e-05, k=0 | 2.5e+04 | < 2.3e-04, k=0 | 1.1e+05 | < 2.3e-03, k=0 | 1.1e+06 |
| 2a | SI1000 | 0.0001 | simple | 100000 | 39975 | 0.4 | < 5.8e-05, k=0 | 2.6e+04 | < 2.3e-04, k=0 | 1e+05 | < 2.3e-03, k=0 | 1e+06 |
| 2a | SI1000 | 0.0001 | pass | 100000 | 71796 | 0.718 | 1.0e-05, k=1 | 9e+03 | < 2.3e-04, k=0 | 6.5e+04 | < 2.3e-03, k=0 | 6.5e+05 |
| 2a | SI1000 | 0.0003 | better | 100000 | 7685 | 0.0769 | < 3.0e-04, k=0 | 1.1e+05 | - | - | < 2.3e-03, k=0 | 8.8e+05 |
| 2a | SI1000 | 0.0003 | simple | 100000 | 6359 | 0.0636 | < 3.6e-04, k=0 | 1.3e+05 | - | - | < 2.3e-03, k=0 | 8.3e+05 |
| 2a | SI1000 | 0.0003 | pass | 100000 | 35786 | 0.358 | < 6.4e-05, k=0 | 2e+04 | < 2.3e-04, k=0 | 7.2e+04 | < 2.3e-03, k=0 | 7.2e+05 |
| 2a | SI1000 | 0.0005 | better | 100000 | 1366 | 0.0137 | < 1.7e-03, k=0 | 6.4e+05 | - | - | < 2.3e-03, k=0 | 8.8e+05 |
| 2a | SI1000 | 0.0005 | simple | 100000 | 988 | 0.00988 | < 2.3e-03, k=0 | 8.6e+05 | - | - | - | - |
| 2a | SI1000 | 0.0005 | pass | 100000 | 17428 | 0.174 | 4.3e-05, k=1 | 4.7e+04 | < 2.3e-04, k=0 | 8.2e+04 | < 2.3e-03, k=0 | 8.2e+05 |
| 2a | SI1000 | 0.001 | better | 200000 | 29 | 0.000145 | < 7.9e-02, k=0 | 8.2e+07 | - | - | - | - |
| 2a | SI1000 | 0.001 | simple | 200000 | 18 | 9e-05 | < 1.3e-01, k=0 | 1.3e+08 | - | - | - | - |
| 2a | SI1000 | 0.001 | pass | 200000 | 4826 | 0.0241 | < 4.8e-04, k=0 | 4.9e+05 | - | - | < 1.2e-03, k=0 | 1.2e+06 |
| 2b | SD6 | 1e-05 | better | 100000 | 92766 | 0.928 | < 2.5e-05, k=0 | 8.8e+03 | < 2.3e-04, k=0 | 8.1e+04 | < 2.3e-03, k=0 | 8.1e+05 |
| 2b | SD6 | 1e-05 | simple | 100000 | 91785 | 0.918 | < 2.5e-05, k=0 | 8.7e+03 | < 2.3e-04, k=0 | 8e+04 | < 2.3e-03, k=0 | 8e+05 |
| 2b | SD6 | 1e-05 | pass | 100000 | 97290 | 0.973 | < 2.4e-05, k=0 | 1.9e+03 | < 2.3e-04, k=0 | 1.8e+04 | < 2.3e-03, k=0 | 1.8e+05 |
| 2b | SD6 | 3e-05 | better | 100000 | 80040 | 0.8 | < 2.9e-05, k=0 | 9.5e+03 | < 2.3e-04, k=0 | 7.6e+04 | < 2.3e-03, k=0 | 7.6e+05 |
| 2b | SD6 | 3e-05 | simple | 100000 | 77668 | 0.777 | < 3.0e-05, k=0 | 9.4e+03 | < 2.3e-04, k=0 | 7.3e+04 | < 2.3e-03, k=0 | 7.3e+05 |
| 2b | SD6 | 3e-05 | pass | 100000 | 91991 | 0.92 | < 2.5e-05, k=0 | 2e+03 | < 2.3e-04, k=0 | 1.8e+04 | < 2.3e-03, k=0 | 1.8e+05 |
| 2b | SD6 | 0.0001 | better | 100000 | 47270 | 0.473 | < 4.9e-05, k=0 | 1.3e+04 | < 2.3e-04, k=0 | 6e+04 | < 2.3e-03, k=0 | 6e+05 |
| 2b | SD6 | 0.0001 | simple | 100000 | 42650 | 0.426 | < 5.4e-05, k=0 | 1.2e+04 | < 2.3e-04, k=0 | 5.3e+04 | < 2.3e-03, k=0 | 5.3e+05 |
| 2b | SD6 | 0.0001 | pass | 100000 | 75471 | 0.755 | 1.3e-05, k=1 | 2.3e+03 | < 2.3e-04, k=0 | 1.7e+04 | < 2.3e-03, k=0 | 1.7e+05 |
| 2b | SD6 | 0.0003 | better | 100000 | 10698 | 0.107 | 4.4e-04, k=5 | 3.3e+04 | < 2.3e-04, k=0 | 3.5e+04 | < 2.3e-03, k=0 | 3.5e+05 |
| 2b | SD6 | 0.0003 | simple | 100000 | 7910 | 0.0791 | 2.5e-04, k=2 | 3.5e+04 | - | - | < 2.3e-03, k=0 | 2.8e+05 |
| 2b | SD6 | 0.0003 | pass | 100000 | 42094 | 0.421 | 4.6e-04, k=20 | 3.8e+03 | < 2.3e-04, k=0 | 1.6e+04 | < 2.3e-03, k=0 | 1.6e+05 |
| 2b | SD6 | 0.0005 | better | 100000 | 2463 | 0.0246 | 1.2e-03, k=3 | 9.8e+04 | - | - | < 2.3e-03, k=0 | 2.4e+05 |
| 2b | SD6 | 0.0005 | simple | 100000 | 1517 | 0.0152 | 1.3e-03, k=2 | 1.3e+05 | - | - | < 2.3e-03, k=0 | 1.9e+05 |
| 2b | SD6 | 0.0005 | pass | 100000 | 22678 | 0.227 | 1.8e-03, k=42 | 6.6e+03 | < 2.3e-04, k=0 | 1.5e+04 | < 2.3e-03, k=0 | 1.5e+05 |
| 2b | SD6 | 0.001 | better | 200000 | 115 | 0.000575 | 1.7e-02, k=2 | 2.7e+06 | - | - | - | - |
| 2b | SD6 | 0.001 | simple | 200000 | 41 | 0.000205 | 2.4e-02, k=1 | 7e+06 | - | - | - | - |
| 2b | SD6 | 0.001 | pass | 200000 | 8510 | 0.0425 | 1.1e-02, k=100 | 3.2e+04 | - | - | < 1.2e-03, k=0 | 1.4e+05 |
| 2b | SI1000 | 1e-05 | better | 100000 | 93436 | 0.934 | < 2.5e-05, k=0 | 8.3e+03 | < 2.3e-04, k=0 | 7.8e+04 | < 2.3e-03, k=0 | 7.8e+05 |
| 2b | SI1000 | 1e-05 | simple | 100000 | 92945 | 0.929 | < 2.5e-05, k=0 | 8.3e+03 | < 2.3e-04, k=0 | 7.7e+04 | < 2.3e-03, k=0 | 7.7e+05 |
| 2b | SI1000 | 1e-05 | pass | 100000 | 97919 | 0.979 | < 2.4e-05, k=0 | 1.8e+03 | < 2.3e-04, k=0 | 1.8e+04 | < 2.3e-03, k=0 | 1.8e+05 |
| 2b | SI1000 | 3e-05 | better | 100000 | 81865 | 0.819 | < 2.8e-05, k=0 | 8.9e+03 | < 2.3e-04, k=0 | 7.3e+04 | < 2.3e-03, k=0 | 7.3e+05 |
| 2b | SI1000 | 3e-05 | simple | 100000 | 80370 | 0.804 | < 2.9e-05, k=0 | 8.8e+03 | < 2.3e-04, k=0 | 7.1e+04 | < 2.3e-03, k=0 | 7.1e+05 |
| 2b | SI1000 | 3e-05 | pass | 100000 | 93880 | 0.939 | < 2.5e-05, k=0 | 1.9e+03 | < 2.3e-04, k=0 | 1.7e+04 | < 2.3e-03, k=0 | 1.7e+05 |
| 2b | SI1000 | 0.0001 | better | 100000 | 51451 | 0.515 | < 4.5e-05, k=0 | 1.2e+04 | < 2.3e-04, k=0 | 6e+04 | < 2.3e-03, k=0 | 6e+05 |
| 2b | SI1000 | 0.0001 | simple | 100000 | 48524 | 0.485 | < 4.7e-05, k=0 | 1.1e+04 | < 2.3e-04, k=0 | 5.5e+04 | < 2.3e-03, k=0 | 5.5e+05 |
| 2b | SI1000 | 0.0001 | pass | 100000 | 80895 | 0.809 | < 2.8e-05, k=0 | 2.1e+03 | < 2.3e-04, k=0 | 1.7e+04 | < 2.3e-03, k=0 | 1.7e+05 |
| 2b | SI1000 | 0.0003 | better | 100000 | 13453 | 0.135 | < 1.7e-04, k=0 | 2.7e+04 | < 2.3e-04, k=0 | 3.6e+04 | < 2.3e-03, k=0 | 3.6e+05 |
| 2b | SI1000 | 0.0003 | simple | 100000 | 11299 | 0.113 | < 2.0e-04, k=0 | 2.6e+04 | < 2.3e-04, k=0 | 3e+04 | < 2.3e-03, k=0 | 3e+05 |
| 2b | SI1000 | 0.0003 | pass | 100000 | 51666 | 0.517 | 1.5e-05, k=1 | 2.9e+03 | < 2.3e-04, k=0 | 1.5e+04 | < 2.3e-03, k=0 | 1.5e+05 |
| 2b | SI1000 | 0.0005 | better | 100000 | 3456 | 0.0346 | < 6.7e-04, k=0 | 7.1e+04 | - | - | < 2.3e-03, k=0 | 2.5e+05 |
| 2b | SI1000 | 0.0005 | simple | 100000 | 2561 | 0.0256 | < 9.0e-04, k=0 | 7.8e+04 | - | - | < 2.3e-03, k=0 | 2e+05 |
| 2b | SI1000 | 0.0005 | pass | 100000 | 32329 | 0.323 | < 7.1e-05, k=0 | 4.2e+03 | < 2.3e-04, k=0 | 1.4e+04 | < 2.3e-03, k=0 | 1.4e+05 |
| 2b | SI1000 | 0.001 | better | 200000 | 260 | 0.0013 | < 8.9e-03, k=0 | 1.1e+06 | - | - | - | - |
| 2b | SI1000 | 0.001 | simple | 200000 | 128 | 0.00064 | < 1.8e-02, k=0 | 1.9e+06 | - | - | - | - |
| 2b | SI1000 | 0.001 | pass | 200000 | 18459 | 0.0923 | 1.4e-04, k=3 | 1.2e+04 | - | - | < 1.2e-03, k=0 | 1.1e+05 |

Set 2. No hand-off failure remains: among 919,164 accepted shots of the better rule and 882,993 of the simple rule,
every failing shot is one where the pass alone also fails, 14 and 8 shots at pass scores from 0.015 to 0.49, and the
cuts at 10% and 1% remove all of them. The source rounds reject 2% of the pass-OK shots at $10^{-5}$, 15 to 22% at
$10^{-4}$ and 80 to 92% at $10^{-3}$, and they dominate the cost. The better rule accepts 0.5 to 1% more shots than the simple
rule at $10^{-5}$, 6 to 11% more at $10^{-4}$ and 1.6 to 2.8 times as many at $10^{-3}$. At the loosest cut the
hand-off raises the volume per output by a factor 1.8 to 5.7 at $p \le 10^{-4}$, and by much more at $10^{-3}$,
where the yield falls to $10^{-3}$ and below.

Set 1. The hand-off fails on shots where the pass alone does not: 4 of 1.17 million accepted shots under SD6 and 10 of
1.34 million under SI1000 at $10^{-4}$, and 8 of 0.10 million and 39 to 48 of 0.15 million at $3\times10^{-4}$. None
at $10^{-5}$ in 3.5 million. Nearly all sit at the floor of the score, with zero cat parities and zero labels and an X
error on the output. This is the cat-parity path of section 6, with all three $\mu_j$ wrong. Its rate,
$P\approx 2.6\times10^{-6}$ under SD6 and $5.6\times10^{-6}$ under SI1000 at $10^{-4}$, matches $p_\kappa^{\,3}$ with
$p_\kappa$ of $150p$ to $250p$, and no cut removes it. `validate/diag_set1_SD6_1e-4.log` lists the four SD6 shots.

We repeated the four set-1 points at $10^{-4}$ and $3\times10^{-4}$ with $r = 5$, on the same pass shots and the
same shor3 cats. The outputs are in `r5/` and the table in `validate/table_r5.md`. The cat-parity floor drops to
$p_\kappa^{\,5}$, and no failure remains. The yield falls by 13
to 42% and the volume per output rises by 20 to 75%. The single-fault test with $r = 5$ gives 0 failures under both
rules.

| set | noise | $p$ | rule | $N_{\rm total}$ | accepted | yield | $P$ at the loosest cut | volume | $P$ at yield 10% | volume | $P$ at yield 1% | volume |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | SD6 | 0.0001 | better | 4000000 | 1028308 | 0.257 | < 2.2e-06, k=0 | 1.7e+04 | < 5.8e-06, k=0 | 4.3e+04 | < 5.8e-05, k=0 | 4.3e+05 |
| 1 | SD6 | 0.0001 | simple | 4000000 | 1016914 | 0.254 | < 2.3e-06, k=0 | 1.7e+04 | < 5.8e-06, k=0 | 4.2e+04 | < 5.8e-05, k=0 | 4.2e+05 |
| 1 | SD6 | 0.0003 | better | 4000000 | 69611 | 0.0174 | < 3.3e-05, k=0 | 1.4e+05 | - | - | < 5.8e-05, k=0 | 2.5e+05 |
| 1 | SD6 | 0.0003 | simple | 4000000 | 67337 | 0.0168 | < 3.4e-05, k=0 | 1.5e+05 | - | - | < 5.8e-05, k=0 | 2.4e+05 |
| 1 | SI1000 | 0.0001 | better | 4000000 | 1137023 | 0.284 | < 2.0e-06, k=0 | 1.5e+04 | < 5.8e-06, k=0 | 4.4e+04 | < 5.8e-05, k=0 | 4.4e+05 |
| 1 | SI1000 | 0.0001 | simple | 4000000 | 1119543 | 0.28 | < 2.1e-06, k=0 | 1.5e+04 | < 5.8e-06, k=0 | 4.2e+04 | < 5.8e-05, k=0 | 4.2e+05 |
| 1 | SI1000 | 0.0003 | better | 4000000 | 92636 | 0.0232 | < 2.5e-05, k=0 | 8.8e+04 | - | - | < 5.8e-05, k=0 | 2e+05 |
| 1 | SI1000 | 0.0003 | simple | 4000000 | 88414 | 0.0221 | < 2.6e-05, k=0 | 9e+04 | - | - | < 5.8e-05, k=0 | 2e+05 |

## 12. Open issues

1. Strict post-selection over $r$ source rounds still dominates the set-2 yield. A BB round under SI1000 fires a
   check in about 22% of shots at $5\times10^{-4}$. Keeping distance $d_{\rm eff}$ with a better yield needs a decoder
   over the pass and the hand-off's source rounds together, the way G3 decodes set 3. That decoder does not exist for
   the BB pass yet.
2. The pass's own failures assume its ideal final round. The hand-off makes that round's cost explicit.
3. The cats come from offline factories with enough copies to deliver one per repetition. The volume counts
   attempts per verified cat, not the number of factories.
4. The pair test covers every risky pair and a sample of near pairs. Combinations of three or more faults rest on the
   argument of section 6 and on the cat bound.
5. s2k SI1000 $2\times10^{-3}$ s7317 has no decoded pass chunk and is not in the queue.
6. For set 1, $r = d_{\rm eff} = 3$ leaves the cat-parity floor $p_\kappa^{\,3}$ above the pass's own failure rate
   from $p = 10^{-4}$ on. A larger $r$ removes it at the cost of more source rounds, which for Shor are short. We
   compare $r = 5$ in section 11.

## 13. Where we depart from the spec, and why

* Between repetitions the source runs its Z checks only. The X sector needs them, and the destructive X readout gives
  the Z sector an exact final round.
* The target gets no round before $CZ_1$. X faults before $CZ_1$ act on $|+\rangle$ and do nothing.
* A cat whose verification fires is replaced by its factory, and the shot goes on.
* The better rule keeps the Z sector strict. Decoding it failed the single-fault test.
* Both rules check the cat parities against the target decoder's crossing labels. Strict cat parities alone do not
  keep the distance, as section 10 shows.
* We convert the protosim IR with a copy of post/pir2stim that also records where every tick starts. It emits the
  same instructions.

## 14. Drivers, speeds, outputs

Queue and runner, one job per line, idempotent, run at nice 19:

    nice -n 19 bash @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/drivers/handoff_runq.sh @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/drivers/handoff_queue.txt
    bash @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/drivers/handoff_job.sh set2 s2k SI1000 0.0005 7102
    bash @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/drivers/handoff_job.sh set1 set1_baseline SI1000 0.0001 9105 4000000

The queue holds the 24 decoded set-2 chunks of s2/prod and the six set-1 runs of $4\times10^6$ shots at
$p = 10^{-5}$, $10^{-4}$ and $3\times10^{-4}$. A set-1 job pipes the engine through src/set1_filter.py, which keeps
the strict-accepted rows and the first rejecting tick of the completed rows, writes the pass volume with
src/passvol.py and runs the hand-off. A file `HOLD` in this folder makes the hand-off step exit at once, so the
engine runs can go on alone.

Measured speeds, one core at nice 19 next to two other jobs:

| step | speed |
|---|---|
| set-1 engine, strict-accepted rows through the filter | 4 to 7 minutes per $4\times10^6$ attempts, 10,000 to 17,000 per second |
| set-1 hand-off, $r=3$ | 1.8 million pass shots in 12 minutes at $10^{-4}$ under SI1000, 3.7 million in 8 minutes at $10^{-5}$ |
| set-1 hand-off, $r=5$ | 1.8 million pass shots in 17 minutes at $10^{-4}$ under SI1000 |
| set-2 chunk, including the BB decoder start for re-decoding | 1 to 1.5 minutes, 25 minutes for all 24 |
| target decoding, both sectors with gaps and labels | 0.1 to 0.4 ms per shot that passes the source rounds |

The re-decoder builds its BB tables, about 0.5 GB, in a temporary folder that it removes at exit, so the tables never
take more than 0.5 GB of disk.

`src/summarize.py --all out.json` prints every point and writes the numbers of section 11, and `src/table.py`
turns them into the tables. The set-2 npz files hold one row per
pass-OK shot, the set-1 files the accepted shots' scores, $1-F$ and gaps with counters.
