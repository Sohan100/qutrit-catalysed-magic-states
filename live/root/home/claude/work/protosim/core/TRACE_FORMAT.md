# Engine `trace` mode: input and output format (version 1)

For the validator (agent V). Command:

```
engine/protosim <file.pir> trace faults=<faultfile> seed=<n> [abort=0|1] [lazy_min=<k>] [out=<tracefile>]
```

Default `out` is stdout, `abort=0` (the whole circuit runs), `lazy_min=0` (see "Ĉ on a set" below).
One shot is run. Noise lines are NOT sampled: the only faults are those of the fault file. Everything else
is deterministic given the PIR, the fault list and the seed (xoshiro256** seeded by splitmix64 from `seed`).

## PIR facts the validator needs (see core/README.md for the full PIR format)

* Extensions written by `core/ir.py`: ops `I` (qubit identity) and `TI` (qutrit identity). Header lines
  `OUTERDATA q..`, `XBAR q..`, `ZBAR q..` (ignore them or use them).
* `OFFLINE_BEGIN id max_attempts` ... `OFFLINE_END id ncond {T|Q nterms coef:rec ..}*`: each condition is
  `T` (Z3) or `Q` (Z2) followed by its number of terms and the terms. `TICK` lines between `OFFLINE_BEGIN`
  and `OFFLINE_END` are block-local and do NOT advance the main tick counter. The block sits right after
  the `TICK` line of the main tick it runs in.
* `DET id tags kind terms..` with `tags` = `-` when there are none.
* `RTDEC` lines: `RTDEC LUT3|LUT2 id TABLE path TARGETS n ids.. SYN r expr..` and
  `RTDEC REPMAJ id MODE ref|maj NB k {BLOCK n q.. expr x (n-1)}*` with prefix expressions
  (`r<i>`, `L<n> c e ..`, `M<n> e ..`). The trace prints every decoder's syndrome and correction, so the
  validator can apply corrections from the trace without implementing the decoders.
* `CQZ rec q` / `CQX rec q` lines appear right after `TICK` (and after offline blocks) and execute before
  the tick's ops.

## Fault file

One fault per line, `#` comments allowed:

```
<line> <target> <p1> <p2> [<p3> <p4>] [attempt=<k>]
@<loc> <p1> <p2> [<p3> <p4>] [attempt=<k>]
```

* `<line>`: index of the noise line in file order (0-based, counting every line whose op is one of
  `QDEP1 QDEP2 QXERR QZERR TDEP1 TDEP2 TXERR TZERR HDEP2`, including lines inside offline blocks).
* `<target>`: index of the location inside that line (0-based): per target for one-qudit channels, per
  pair for `QDEP2`, `TDEP2`, `HDEP2`.
* `@<loc>`: alternatively the flat location index (locations numbered in file order, line by line).
* Pauli exponents: one-qudit channels `x z` (qubit: X^x Z^z with x, z in {0,1}. Qutrit: X^x Z^z with
  x, z in {0,1,2}); `QDEP2`, `TDEP2`: `x1 z1 x2 z2` for the two targets in line order; `HDEP2`: `x1 z1` on the
  qubit, `x2 z2` on the qutrit. Any Pauli is accepted at any location (a Pauli outside the channel's support
  is applied but flagged with `INFO offchannel`).
* The fault acts exactly where its noise line stands: after the op for gate/reset noise, before the
  measurement for measurement noise, at the end of the tick for idle noise. Several faults on one location
  multiply (frame addition).
* Offline blocks: a fault inside a block applies to attempt `k` (default 1) of that block only. Every other
  attempt of a block runs noiselessly in trace mode.

## Output

Lines in execution order. Numbers: probabilities and amplitudes `%.17g`. Bit and trit strings are written
without separators, index 0 first.

```
TRACE 1 seed=<seed> pir=<path>
FAULT loc=<flat> line=<line> target=<t> op=<noise op> tick=<main tick> paulis=<x z [x z]> [attempt=<k>]
REC <idx> tick=<t> value=<v> ideal=<v0> flip=<f> kind=<unlinked|CAT|CATBLOCK|OUTX|FINAL>
CHOICE <seq> kind=CAT tick=<t> group=<g> recs=<i,j,..> ideal=<v_i,v_j,..> P=<p>
CHOICE <seq> kind=CATBLOCK tick=<t> type=<Z|X> recs=<i..j> sigma=<trits> P_sigma=<p> coset=<trits> P_coset=<p> P=<p>
CHOICE <seq> kind=OUTX tick=<t> rec=<i> mask=<bits> ideal=<s> P=<p>
CHOICE <seq> kind=FINAL tick=<t> recs=<i..j> ideal=<m> P=<p>
CHOICE <seq> kind=COSET tick=<t> u=<bits> P=<p>
CHOICE <seq> kind=CATWIN tick=<t> recs=<i,j,..> P=<p>
OFFLINE id=<b> tick=<t> attempt=<k> accepted=<0|1>
RTDEC id=<d> tick=<t> kind=<LUT3|LUT2|REPMAJ> syndrome=<digits> correction=<list of qudit:x:z>
DET <id> tick=<t> value=<v>          # every detector, in evaluation order
INFO <free text>                     # layers, folds, Ĉ events; not needed for validation
STATUS <accepted|completed|aborted|unsupported|offline_fail> abort_tick=<t or -1> lambda=<0|1|2|-1>
FRAMEQ x=<bits> z=<bits>             # final qubit frame, all qubits in id order
FRAMET x=<trits> z=<trits>           # final qutrit frame, all qutrits in id order
PSI_OUT <re0> <im0> <re1> <im1>      # only if the final check ran
END
```

### Meaning of the values

* `REC`: the record value (what a measurement returned) is `value = ideal + flip` (mod 2 or 3). `flip` comes
  from the Pauli frame at the measurement. `ideal` comes from Q for linked records and is 0 for unlinked
  records (gauge convention of spec 4.5). The engine treats an unlinked ideal value as certain. In a dense
  simulation such a record may be random (a gauge outcome: first outer Z-check round after `RX`, `MX` on
  copies, Z checks right after `TRX`, ...). Force the engine's value and renormalize. Only the outcomes listed
  in `CHOICE` lines carry engine probabilities.
* `CHOICE` probabilities are probabilities of the OUTCOME, marginalized over the engine's internal sampling
  steps (mixture or rejection proposals are not choices). They are conditional on everything before them,
  including the forced unlinked outcomes:
  * `CAT`: the ideal values of all records of the group (record order); `P` = probability of this joint
    outcome of the checks in the group. Printed when the first record of the group is measured. Probability
    1 can be a gauge outcome too (linked checks measured right after `TRX` preparation).
  * `CATBLOCK`: `sigma` = the syndrome σ_x (type Z, `H_Z` rows after row reduction, see below) or σ_z (type X).
    `coset` = coordinates of the uniform element c of ker H_Z (type Z) or ker H_X (type X) in the engine's
    basis. Ideal record string = a(σ_x) + c (type Z) or -b(σ_z) + c (type X). `P = P_sigma * P_coset` is the
    probability of the ideal record string, `P_coset = 3^-(dim ker)`.
  * `OUTX`: `P` = probability of the ideal outcome of the outer X check, from ⟨S⟩ (spec 4.3.6).
  * `FINAL`: `ideal` = ideal TMX string m (code order), `P` = P(m) (spec 4.3.7).
  * `COSET`: `u` = representative of the sampled coset {u, u⊕1} with u_0 = 0, `P` = probability of the coset
    given m. Z^u has been added to the qubit frame on the `BRANCHQ` qubits (this shows in `FRAMEQ`).
  * `CATWIN`: a pending Ĉ_B (see below) resolved jointly over a measurement window. `recs` lists every record
    of every `CAT` group and `CATBLOCK` in the window (the linked measurements from this one up to the point where
    their checks span the full syndrome space, with no other Q event in between); `P` is the joint probability
    of the ideal values of all these records (including the uniform coset parts of `CATBLOCK` records). The
    individual `CAT`/`CATBLOCK` choices inside the window are NOT printed (they are covered by `CATWIN`).
* `OFFLINE`: one line per attempt. Acceptance is deterministic in trace mode (no random noise).
* `RTDEC`: `syndrome` digits in order (`-` if none); `correction` = the Pauli applied to the frame as
  `qudit:x:z` entries (qudit ids are qubits for LUT2/REPMAJ, qutrits for LUT3; `-` if none).
* `DET`: value of every detector at its PIR position (0 or nonzero). With `abort=1` the run stops at the first
  nonzero `PS` detector; `STATUS aborted abort_tick=<main tick of that detector>`.
* `STATUS`: `accepted` = no detector fired anywhere and the final catalyst string has zero syndrome and λ = 1
  (strict policy, spec Sec. 6, before the post-processing); `completed` = the circuit ran to the end otherwise.
  `unsupported` = the engine met a case it cannot handle exactly (the reason is printed in an `INFO
  unsupported` line); `offline_fail` = an offline block exhausted its attempts. `lambda` = x_L·(record −
  decoded Ẑ error) as the engine computes it from the raw final record (`-1` if no final check).
* `FRAMEQ`/`FRAMET`: the final Pauli frame (after every decoder and the coset Z^u).
* `PSI_OUT`: the logical output ψ_out = (ψ_0, ψ_1), normalized, in the basis {|Ψ⟩, Z̄|Ψ⟩}. The final state of
  the qubits is `P_frame · (ψ_0 |Ψ⟩ + ψ_1 Z̄ |Ψ⟩)` up to a global phase, where `P_frame` is the Pauli
  X^x Z^z of `FRAMEQ` (Z applied first, then X: the order only changes the global phase) and |Ψ⟩ is the
  noiseless final qubit state with every unlinked record at 0 and every linked record at its ideal value.
  Z̄ = Z on the `BRANCHQ` qubits.

### Conventions the engine uses (needed to read `sigma` and `coset`)

* Row-reduced check matrices: H_Z' = rows of the RREF of H_Z (nonzero rows), same for H_X'. σ_x = H_Z' a and
  σ_z = H_X' b for the representative E_σ = X̂(a)Ẑ(b). The canonical representative a(σ_x) is supported on the
  pivot columns of H_Z' (solve on the pivots), b(σ_z) likewise on the pivots of H_X'.
* Basis of ker H_Z used for `coset`: the null-space basis of H_Z' built from its free columns (for each free
  column f: e_f minus the pivot entries of column f), ordered by free column. Same for ker H_X.
* Q is normalized so that Σ_v ‖φ_v‖² = 1.

### Ĉ on a set (spec 4.3.3)

At the end of a CC layer the engine applies Ĉ on the set X1 of targets whose control carried an X frame.
If min(|X1|, n2 − |X1|) ≤ `lazy_min` (default 0: never, except X1 = all, which is Ĉ_L) it expands Ĉ into Paulis
at once (no random choice). Otherwise Ĉ_B stays pending and is resolved at the next linked catalyst measurement:
* if the linked measurements from there to the next Q event span the full syndrome space (a qsurf cycle group,
  a Steane Z block followed by its X block), by the coset method, reported as one `CATWIN` choice.
* otherwise, if min(|B|, n2 − |B|) ≤ `expand_fallback` (default 4), by expansion and then an ordinary `CAT` or
  `CATBLOCK` choice. Otherwise by the exact string method (Z-type checks) and an ordinary choice.
`lazy_min=99` forces expansion at the layer (small codes only), `lazy_min=-1` or `0` keeps everything lazy.
All paths must give the same probabilities.
