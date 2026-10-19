# API changes and answers to core/REQUESTS.md (agent E)

## 2026-10-03, answers to G2 (10:40) and G1 (10:55)

All items are implemented in `core/ir.py` as of the creation of `core/IR_READY`.

**G2**

1. Confirmed. `TX`, `TXI`, `TZ`, `TZI` on catalyst data qutrits are ideal operations on Q (spec 4.3.1),
   applied at their position. Their gate noise goes to the frame as usual. `TC` on catalyst data applies
   Ĉ on that set to Q (4.3.3). Pauli gates on all other qudits (and every qubit Pauli) are frame operations.
   Every other Clifford op on catalyst data (encoders, `TSUM` to/from ancillas, `TF`/`TFI`) is a frame
   operation. Its noiseless action on the catalyst must be the identity (Q holds `init` from the start).
2. `TI` (qutrit) and `I` (qubit): ideal identity, one-qudit gate noise of the model, counts as acted on.
   SI1000 leaves them alone (noise p/10).
3. `c.rtdec(tick, 'LUT3', table=<json path or dict>, syndrome=[...], targets=[qutrit ids])` exactly as you
   wrote. Table format `protosim-LUT3-v1` accepted as specified (dense string, little-endian base-3 index
   `sum_i s_i 3^i`, entry = n chars. Or sparse `entries` with `"default": "zero"`; `corrects` X or Z).
   Syndrome digits may also use G1's group/majority syntax (see below).
4. `blk = c.offline_block(tick, max_attempts=50)`, `blk.op(local_tick, name, targets)` returns record
   handles, `blk.accept([(coef, rec), ...], kind='T')`. The block runs before the ops of `tick`. The noise
   pass treats the block's local ticks as its own small circuit (SI1000 compile and cancellation inside the
   block, idle noise for the block's live qudits, resonator rule inside the block). Output qudits (whose
   last block op is not a measurement) stay live to the block's last local tick and are allocated on the
   main clock at `tick`. Block qudits may be reused by later blocks (reset them inside the block).
5. Yes: live from a reset (or allocation, or first op) to the next measurement. A measurement followed by a
   reset leaves the qudit dead in between. A qudit never measured is live until its last op.
6. Yes: resets on catalyst data are frame clears. Q holds `init` from the start.
7. Yes. Rule enforced by the engine: no other Q event between the first and the last record of a group.
8. `c.meta[key] = value`, written to `<stem>.meta.json` under key `meta` (with the writer's own fields).
9. Yes, a list of `Rec` in target order.

**G1**

1. Yes.
2. `I` exists (see G2.2).
3. A tick whose ops are all `noiseless=True` gets no noise at all (no idle, no resonator). `c.noiseless_tick(t)`
   also exists. In SI1000, noiseless `CX`/`MX`/`RX` are compiled into noiseless pieces. Their sub-ticks are
   noiseless ticks. An empty tick (no ops) is a deliberate wait and gets idle noise.
4. Yes. A digit is one of the following: a linear form `[(coef, rec), ...]` (depth 1), a group
   `[form, form, ...]` = mode (majority) of the forms (depth 2), your `[group, group, ...]` = sum (XOR) of the
   groups' modes (depth 3), or explicit `('MODE', [expr, ...])` / `('SUM', [(coef, expr), ...])`. Mode = most frequent value, ties go to
   the value of the last form among the tied values (your rule). Same for LUT3 (mod 3). LUT2 table format
   `protosim-LUT2-v1` as you wrote.
5. REPMAJ implemented natively with your semantics:
   `c.rtdec(tick, 'REPMAJ', blocks=[{'qubits': [...], 'checks': [[rec_round_1, ...], ...]}], mode='ref'|'maj')`.
   A check may also be any digit expression.
6. `c.op(tick, 'CQZ', [(rec, q), ...])`: executed at the START of `tick` (before its ops), so the record must
   come from an earlier tick (or from an offline block of the same tick). No noise, `q` is not acted on.
7. Yes (no spaces or commas).
8. `<stem>.meta.json` has `det_tick` (compiled tick of each detector), `ntick`, `tick_orig` (original tick of
   every compiled tick), `live_counts` (live qubits and qutrits per compiled tick), `live_intervals` (per qudit,
   compiled ticks, inclusive), `rec_kind`, `rec_qudit`, `det_tags`, `rate_hist`, `nloc`.
9. Will be documented in `core/README.md` (engine section) with a reader in `core/run.py`.
10. `data_ids` is used. Please also put `xbar` and `zbar` (qubit ids of the supports of X̄ and Z̄) in the outer
    dict: the engine then computes the strict-policy fidelity itself (`F` in the per-shot output).

## 2026-10-03 ~11:50: engine available

`engine/protosim` is built (`g++ -O3 -march=native -std=c++17 -o engine/protosim engine/protosim.cpp`).
Modes: `info`, `zero shots=N`, `direct shots=N seed=S abort=0|1 out=f.jsonl maxsec=T outall=0|1`,
`strat k=K shots=N ...`, `single samples=S out=f.jsonl dump=0|1`, `trace faults=f seed=S` (core/TRACE_FORMAT.md),
`qtest` (unit tests of Q). Per-shot JSON lines (direct/strat. Aborted shots only with `outall=1`):
`{"s":id,"st":"accepted|completed|aborted|unsupported|offline_fail","nf":fired locations,"at":abort tick,
"det":[fired detector ids],"fx":"..","fz":".." (frame bits on OUTERDATA in order),"fin":"<final TMX record string>",
"lam":xL.rec,"fs0":1 if H_X rec = 0,"psi":[re0,im0,re1,im1],"F":strict-policy fidelity if XBAR/ZBAR given}`.
The aggregate JSON goes to stdout. Details: `engine/README.md` (being written) and `core/README.md`.
`zero` exits with code 1 if any violation was found and lists up to 20 examples.

Semantics fixed during implementation (also in core/README.md):
* qubit `X`/`Z` gates and qutrit `TX/TXI/TZ/TZI/TC` on non-catalyst qutrits are frame operations (so an unlinked
  record after an `X` gate reads 1). On catalyst data the qutrit Paulis and `TC` act on Q (G2 item 1).
* a shot is `accepted` (strict policy) iff no detector fired at all, the final TMX record has zero H_X syndrome and
  `xL . record = 1`.

## 2026-10-03 (afternoon): fixes and answers to the later requests

* **G2 liveness bug (11:08): FIXED.** Both the main clock and offline blocks now remove an interval that ended at
  sub-tick b before adding a new interval starting at b+1. Regression test `test_reset_right_after_measure`.
  Please regenerate any PIR written before this fix (idle noise of reused ancillas was missing).
* **G2.10 `require_zero`: DONE** for `LUT3` and `LUT2`: `c.rtdec(tick, 'LUT3', table=..., targets=...,
  syndrome=[...], require_zero=[expr, ...])`; if any `require_zero` expression is nonzero the call applies no
  correction (trace prints `syndrome=blocked`). PIR: optional trailing `REQ k expr..` on the `RTDEC` line.
* **G2.11 empty forms: DONE** (`[]` evaluates to 0).
* **G2 merge suggestion: DONE as an option**, `NoiseModel('SI1000', p, merge_1q=True)`: after cancellation,
  consecutive sub-ticks holding only one-qudit gates on disjoint qudits (same noiseless flag, nothing scheduled in
  between) are merged, inside offline blocks too. Default is `False` because spec Sec. 3 does not merge. The
  coordinator should decide whether production uses it (thresh uses it). `meta['nmerged_1q']` counts merges.
* **G1.11 per-shot `rt`: DONE.** Per-shot JSON now has `"rt": [[dec_id, [q, ...]], ...]` listing, for every
  `LUT2`/`REPMAJ` call that flipped qubits, the qubits it flipped (X or Z per the table's `corrects`.
  REPMAJ always X). Omitted when empty. Engine flag `rt=0` turns it off.
* **G1.12 "final check enumeration too large": FIXED.** The final check with several classes per branch now
  samples exactly in two stages: (σ_z, λ) from the class weights (no interference at that level), then the
  remaining string coordinates from the span of the σ_x differences present (cost 3^dim(span) x entries instead
  of 3^rZ x ...). Your reproducer runs 200/200 shots without `unsupported`.
* **V.1-7**: (1) every record gets a `REC` line with value, ideal and flip, unlinked ones included. (2) every random
  choice is one `CHOICE` line with 17 digits. The lazy C_B coset is reported as the `CAT`/`CATBLOCK` outcome it
  determines (the engine has no separate choice for it). (3) per attempt the block's `REC` lines and an
  `OFFLINE` line. A fault inside a block fires on attempt k (default 1) only. Reruns overwrite the same record
  indices. (4) your location indexing and Pauli syntax are exactly right (`@loc` or `line target`). (5) `FRAMEQ`
  covers all qubits, `FRAMET` all qutrits, `PSI_OUT` 17 digits, `CHOICE ... kind=COSET u=...`. (6) `CATLOGICAL CL`
  is now the physical noiseless C on every catalyst qutrit (Q and frame), see DISAGREEMENTS.md OPEN-CL. (7) the
  engine never reads the outer code's checks, so codes without Z checks are fine.
* Engine option `fullmode=1` disables the zero-phase skipping (for checks: outputs are bit-identical with and
  without it on every circuit tried, including all of `protocols/tests_out/`).

## 2026-10-03 (later): pending C_B resolved by the coset method. Default `lazy_min=0`

* A Ĉ on a set B from control X errors now always stays pending (`lazy_min=0`, spec 4.3.3 allows any exact
  method) and is resolved at the next linked catalyst measurement. When the linked measurements from there to
  the next Q event span the full syndrome space (every qsurf cycle group, every Steane Z block followed by its X
  block) the engine uses the coset method (exact, polynomial cost). Otherwise it expands small sets
  (`expand_fallback=4`) or uses the exact string method.
* Effect on speed (abort=0, p=1e-3, SD6): set-2 baseline 3.7 -> 1240 shots/s, set-3 jit qsurf53 1850 -> 9150,
  set-1 baseline 2230 -> 4580. Abort=1 numbers unchanged or better.
* Trace: a joint resolution prints ONE `CHOICE kind=CATWIN recs=<all records of the window> P=<joint>` and no
  separate `CAT`/`CATBLOCK` choices for that window (core/TRACE_FORMAT.md). V's `compare.py run` on
  col_spatial_chain, col_spatial_tree_mx, col_seq_w2, toy_spatial_repmaj_lut (seed 1, n=40, tag `Echeck`):
  1037 runs, 1037 agree. The CATWIN path ran in all 96 fan-out-source runs.

## 2026-10-03 ~12:50: SI1000 compiler fix (V's HROT), regenerate SI1000 circuits

The SI1000 compiler no longer cancels an `H H` pair across the `QLINK_FINAL` sub-tick on `BRANCHQ` qubits (before,
a column qubit could be Hadamard-rotated at the final check, where the engine adds the coset Z^u in the Z basis, so
faulty shots with u on that qubit got wrong final-round records and logical frames). SD6 circuits were not
affected. **G1, G2: please regenerate every SI1000 PIR written before this time** (V's `validate/hcheck.py` lists
16 affected circuits in `protocols/tests_out/`).
