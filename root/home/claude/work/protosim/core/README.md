# core/ : protosim IR builder, PIR format, noise passes, driver (agent E)

Spec: `../protosim_spec.md` (Sec. 3, 4.6, 4.7, 8). Answers to the other agents' requests and later API
changes: `API_CHANGES.md`. Engine: `../engine/README.md`.

| file | role |
|---|---|
| `ir.py` | builder API (`Circuit`, `NoiseModel`, `OfflineBlock`, `Rec`), validation, SI1000 compiler, noise pass, PIR writer, PIR reader `read_pir` |
| `gf3.py` | small GF(3)/GF(2) linear algebra |
| `run.py` | driver: builds the engine, runs modes, reads outputs, stratified estimates, fidelity helper |
| `tests/test_ir.py` | test (d): builder, validation, noise passes, SI1000 compiler, reader (`python3 core/tests/test_ir.py`) |
| `tests/test_qops.py`, `tests/qref.py` | test (c): every Q operation of the engine against explicit 3^n state vectors |
| `tests/circuits.py` | test circuits: bare factory (a), colour-code factory (b), synthetic set-3 benchmark (e) |
| `TRACE_FORMAT.md` | the engine's `trace` mode (for the validator) |
| `API_CHANGES.md` | answers to `REQUESTS.md` and every interface change |

Engine tests (a, b, e, skip-vs-full): `python3 engine/tests/run_engine_tests.py`.

## Builder API

Run Python from `@QCAT_ROOT@/root/home/claude/work/protosim` (or put it on `sys.path`) and `from core.ir import Circuit, NoiseModel`.

```python
from core.ir import Circuit, NoiseModel, load_code

c = Circuit()
q = c.qubit('name')                 # qubit id, module Q (ids 0, 1, 2, ... in creation order)
t = c.qutrit('name')                # qutrit id, module T (separate id space)
qs = c.qubits(5, 'col'); ts = c.qutrits(7, 'cat')       # several at once

c.set_catalyst(code, data_ids, init='plus'|'omega')  # code: dict in codes.json schema, or a name for load_code
c.set_branches(w); c.branch_qubit(r, q)             # w branch bits, BRANCHQ qubit of bit r at the final check
c.set_outer(dict(data_ids=[...], xbar=[...], zbar=[...], ...))   # anything JSON-able; these 3 keys are used
c.meta['key'] = value                               # free metadata, stored in <stem>.meta.json

recs = c.op(tick, 'M', [q1, q2])                    # measurements return a list of Rec handles (target order)
c.op(tick, 'CX', [c0, t0, c1, t1])                  # pairs flattened, or [(c0, t0), (c1, t1)]
c.op(tick, 'CC', [(r, q, t), ...])                  # branch bit, control qubit, target qutrit
c.op(tick, 'H', [q], noiseless=True)                # no gate noise for this op
c.op(tick, 'TM', [a], link=('CAT', 'g7', 'Z', {0: 1, 1: 2}))   # catalyst check record (group, type, h)
c.op(tick, 'TMX', [a], link=('CAT', 'g7', 'X', {0: 1, 4: 1}))
c.op(tick, 'TM', a_block, link=('CATBLOCK', 'Z'))   # Steane A block (n2 targets, position i = data i)
c.op(tick, 'TMX', b_block, link=('CATBLOCK', 'X'))  # Steane B block
c.op(tick, 'MX', [a], link=('OUTX', [0, 1, 1, 0, 0]))  # outer X check with column overlap mask (or an int)
c.op(tick, 'TMX', cat_ids, link=('FINAL',))         # final check, all catalyst data in code order
c.op(tick, 'CQZ', [(rec, q), ...])                  # classical control (also CQX), see below
c.catlogical(tick, 'ZL', power=1)                   # ideal XL / ZL / CL on Q after the ops of `tick`
did = c.detector([(coef, rec), ...], kind='Q'|'T', tags=('PS', 'ZS'))   # returns the detector id
c.rtdec(tick, 'LUT3', table=path_or_dict, targets=[...], syndrome=[digit, ...])
c.rtdec(tick, 'LUT2', table=path_or_dict, targets=[...], syndrome=[digit, ...])
c.rtdec(tick, 'REPMAJ', blocks=[{'qubits': [...], 'checks': [[rec_round1, ...], ...]}], mode='ref'|'maj')
blk = c.offline_block(tick, max_attempts=50)        # verified-ancilla factory, runs before the ops of `tick`
r = blk.op(local_tick, 'TM', [...]); blk.accept([(1, r[0]), (2, r[1])], kind='T')
c.alloc(tick, qubits=[...], qutrits=[...])          # prepared-state allocation (live from `tick`, no reset)
c.noiseless_tick(tick)                              # whole tick noiseless (no gate, idle or resonator noise)
meta = c.write('x.pir', NoiseModel('SD6'|'SI1000'|'NONE', p, resonator='module'|'global', merge_1q=False))
```

`NoiseModel(..., merge_1q=True)` (SI1000 only) merges consecutive sub-ticks that hold only one-qudit gates on
disjoint qudits after cancellation (thresh's production compile). Default off as in spec Sec. 3.
`c.rtdec(tick, 'LUT3'|'LUT2', ..., require_zero=[expr, ...])`: no correction if any of these is nonzero.

### Ops

| module | ops | noise SD6(p) | noise SI1000(p) |
|---|---|---|---|
| qubit gates | `H X Z I` | `QDEP1(p)` after | `QDEP1(p/10)` after |
| qubit 2q | `CX CZ` | `QDEP2(p)` after | `CX` compiled, `CZ`: `QDEP2(p)` |
| qubit reset | `R` / `RX` | `QXERR(p)` / `QZERR(p)` after | `R`: `QXERR(2p)` after, `RX` = `R` then `H` |
| qubit meas | `M` / `MX` | `QXERR(p)` / `QZERR(p)` before | `M`: `QXERR(5p)` before, `MX` = `H` then `M` |
| qutrit gates | `TF TFI TX TXI TZ TZI TC TI` | `TDEP1(p)` after | `TDEP1(p/10)` after |
| qutrit 2q | `TSUM TSUMI TCZ TCZI` | `TDEP2(p)` after | `TSUM`/`TSUMI` compiled, `TCZ`/`TCZI`: `TDEP2(p)` |
| qutrit reset | `TR` / `TRX` | `TXERR(p)` / `TZERR(p)` after | `TR`: `TXERR(2p)`, `TRX` = `TR` then `TF` |
| qutrit meas | `TM` / `TMX` | `TXERR(p)` / `TZERR(p)` before | `TM`: `TXERR(5p)` before, `TMX` = `TFI` then `TM` |
| hybrid | `CC` (r, q, t) | `HDEP2(p)` after | `HDEP2(p)` after |
| idle (live, not acted on) | | `QDEP1(p)`/`TDEP1(p)` | `QDEP1(p/10)`/`TDEP1(p/10)`, plus `DEP1(2p)` if the tick has a noisy reset or measurement in the qudit's module (`resonator='global'`: in any module) |
| classical | `CQZ CQX` | none | none |

`I`/`TI` are identity slots (gate noise, counts as acted on), for correction ticks.

### Rules

* **Ticks** are absolute non-negative ints. Every tick from 0 to the last used tick is a time step. A tick with no
  ops is a deliberate wait (live qudits idle). Ops of one tick must act on disjoint qudits (`CC` uses its qubit and
  its qutrit). Classical control and decoders do not count as acting on a qudit.
* **Order inside a tick**: offline blocks of the tick, then `CQZ`/`CQX` (records from earlier ticks), then the ops,
  then (after the noise) `RTDEC` and `CATLOGICAL` in insertion order.
* **Liveness** (idle noise): a qudit is live from its first op, reset or allocation to its last op. A measurement
  followed later by a reset (or allocation) leaves it dead in between. Offline-block outputs (block qudits whose last
  block op is not a measurement) are allocated at the block's tick.
* **Noiseless**: an op with `noiseless=True` gets no gate noise. A tick whose ops are all noiseless, or flagged with
  `noiseless_tick`, gets no noise at all.
* **SI1000 compile** (spec Sec. 3): a tick is split into `pre` (`H`/`TF` before `CX`/`TSUM`/`TSUMI` targets,
  `H`/`TFI` before `MX`/`TMX`), `main` (everything else, with `CZ`/`TCZ`/`TCZI` in place of the sums, `R`/`TR`/`M`/`TM`
  in place of the X-basis versions) and `post` (`H`/`TFI` after the sum targets, `H`/`TF` after `RX`/`TRX`). Then
  `H H`, `TF TFI`, `TFI TF` on the same qudit cancel when nothing acts on it in between (classical control, decoder
  targets, `CATLOGICAL` and, on the `BRANCHQ` qubits, the final check block cancellation). Sub-ticks emptied by cancellation are deleted. Ticks empty in the
  input stay. Noiseless flags are inherited. Record numbering and links are unchanged by the compiler.
* **Catalyst semantics** (engine): Q holds `init` from the start. `TX/TXI/TZ/TZI/TC` on catalyst data act on Q.
  Every other op on catalyst data is a frame operation whose noiseless action on the catalyst must be the identity
  (encoders before the first Q event, syndrome-extraction couplings to ancillas, `TF`/`TFI` of compiled
  measurements). Resets on catalyst data are only allowed before the first Q event (preparation).
* **Records** are numbered globally in execution order: per main tick, records of its offline blocks first, then
  the tick's measurements in op order and target order. Unlinked records have ideal value 0 (gauge convention of
  spec 4.5). Linked records get their ideal value from Q.
* **Links**: `CAT` needs a single-target `TM` (type Z) or `TMX` (type X) and `h` in the row space of `H_Z` or `H_X`
  (checked). All records of one group are resolved together. No other Q event may lie between them. `CATBLOCK`
  needs `n2` targets. `OUTX` needs a single-target `M`/`MX` and a `w`-bit mask. `FINAL` needs `TMX` on exactly the
  catalyst data in code order.
* **CC layers**: a maximal run of `CC` ops with the same branch bit and no other Q event in between (Q events:
  links, `CATLOGICAL`, Paulis/`TC` on catalyst data, offline blocks touching catalyst data). A layer must target
  every catalyst data qutrit exactly once (checked).
* **Detectors**: `kind='Q'` (Z2, qubit records) or `'T'` (Z3, qutrit records). Placed in the PIR right after the
  compiled tick holding their last record. Tags are free tokens (`PS` = strict post-selection).

### Decoder syndromes

A syndrome digit (LUT2/LUT3, REPMAJ checks) is an expression:

* `[(coef, rec), ...]`: linear form (mod 2 for LUT2/REPMAJ, mod 3 for LUT3).
* `[form, form, ...]`: a group, the mode (majority) of the forms.
* `[group, group, ...]`: the sum (XOR) of the groups' modes.
* `('MODE', [expr, ...])`, `('SUM', [(coef, expr), ...])`: explicit forms. A bare `Rec` is its value.

Mode = most frequent value. Ties go to the value of the last sub-expression among the tied values.
Tables (`protosim-LUT3-v1` / `protosim-LUT2-v1`, JSON): `{"corrects": "X"|"Z", "n": len(targets), "r": ndigits,
"dense": true, "table": "<base^r * n chars>"}` with entry index `sum_i s_i base^i` (little-endian) and entry
`table[idx*n:(idx+1)*n]` = correction vector c, applied as `x_j += c_j` (or `z_j`) on `targets[j]`. Or
`"dense": false, "entries": {"<s_0..s_{r-1}>": "<n chars>"}, "default": "zero"` (missing: no correction).
The table holds the correction to apply, not the error. A dict table is written to `<stem>.lut<k>.json`.

REPMAJ (per block, check k = parity of `Z_{q_k} Z_{q_{k+1}}`): `p_0 = 0`, `p_i = p_{i-1} xor s_{i-1}`. Mode `ref`:
`X` on every `q_i` with `p_i = 1`. Mode `maj`: if `sum p_i > n/2`, `X` on every `q_i` with `p_i = 0`, else on every
`q_i` with `p_i = 1`.

## Worked example: the bare factory (spec Sec. 1, test (a))

```python
from core.ir import Circuit, NoiseModel
triv = dict(name='triv_1_1_1', n=1, HX=[], HZ=[], xL=[1], zL=[1])
c = Circuit()
q = c.qubit('col'); t = c.qutrit('cat')
c.set_catalyst(triv, [t], init='omega')
c.set_branches(1); c.branch_qubit(0, q)
c.set_outer(dict(data_ids=[q], xbar=[q], zbar=[q]))
c.op(0, 'RX', [q])
c.op(1, 'CC', [(0, q, t)])
c.op(2, 'TX', [t])                      # the shift X_L (acts on Q)
c.op(3, 'CC', [(0, q, t)])
fin = c.op(4, 'TMX', [t], link=('FINAL',))
meta = c.write('bare.pir', NoiseModel('SD6', 1e-3))
```

gives

```
PIR 1
# noise SD6 p=0.001 resonator=module merge_1q=0
QUBITS 1
QUTRITS 1
CATALYST bare.catalyst.json triv_1_1_1 init=omega 0
BRANCHES 1
BRANCHQ 0 0
OUTER bare.outer.json
OUTERDATA 0
XBAR 0
ZBAR 0
TICK  # 0 (orig 0 main)
RX 0
QZERR 0.001 0
TICK  # 1 (orig 1 main)
CC 0 0 0
HDEP2 0.001 0 0
TICK  # 2 (orig 2 main)
TX 0
TDEP1 0.001 0
QDEP1 0.001 0
TICK  # 3 (orig 3 main)
CC 0 0 0
HDEP2 0.001 0 0
TICK  # 4 (orig 4 main)
TZERR 0.001 0
QLINK_FINAL
TMX 0
```

## PIR format (version 1)

Text, one instruction per line, `#` starts a comment. Header lines (before the first `TICK`):
`PIR 1`, `QUBITS n`, `QUTRITS n`, `CATALYST <json> <name> init=plus|omega t0 .. t_{n2-1}` (json path relative to
the PIR's directory, a list in the codes.json schema), `BRANCHES w`, `BRANCHQ r q`, `OUTER <json>`, and the
extensions `OUTERDATA q..` (outer data ids in order), `XBAR q..`, `ZBAR q..`.

Body: `TICK` starts the next main tick (numbered from 0). Inside `OFFLINE_BEGIN id max_attempts` ...
`OFFLINE_END id ncond {T|Q nterms coef:rec ...}*` the `TICK` lines are block-local and do not advance the main
tick. A block appears right after the `TICK` line of the main tick it runs in, before that tick's ops.

| line | meaning |
|---|---|
| `R RX H X Z I M MX q..`, `CX CZ c t ..` | qubit ops |
| `TR TRX TF TFI TX TXI TZ TZI TC TI TM TMX t..`, `TSUM TSUMI TCZ TCZI c t ..` | qutrit ops |
| `CC r q t ..` | hybrid gates (triples) |
| `CQZ rec q ..`, `CQX rec q ..` | if qubit record `rec` is 1 apply Z (X) to `q`'s frame |
| `QLINK_CAT g Z\|X pos:coef ..` | links the next (single-target) `TM`/`TMX`. After SI1000 compilation an X-type link precedes a `TM` |
| `QLINK_CATBLOCK Z\|X`, `QLINK_OUTX b_0 .. b_{w-1}`, `QLINK_FINAL` | links the next measurement op |
| `CATLOGICAL XL\|ZL\|CL power` | ideal logical op on Q |
| `DET id tags Q\|T coef:rec ..` | detector (tags comma list or `-`) |
| `RTDEC LUT3\|LUT2 id TABLE path TARGETS n ids.. SYN r expr..` | lookup decoder |
| `RTDEC REPMAJ id MODE ref\|maj NB k {BLOCK n q_0..q_{n-1} expr_0..expr_{n-2}}*` | repetition majority decoder |
| `QDEP1 QXERR QZERR TDEP1 TXERR TZERR p ids..`, `QDEP2 TDEP2 p a b ..`, `HDEP2 p q t ..` | noise |

Expressions (prefix notation): `r<i>` = record i; `L<n> c_1 e_1 .. c_n e_n` = linear combination.
`M<n> e_1 .. e_n` = mode. Noise locations are numbered in file order: each noise line is one location per target
(per pair for the two-qudit channels); `read_pir` reports `loc0` per line.

Records are numbered in the order measurement ops appear in the file (multi-target ops in target order).

Within a tick the writer emits: offline blocks, classical control, measurement-before noise, ops (each linked
measurement on its own line after its `QLINK_*` line), gate-after noise, idle noise, resonator noise, detectors
whose last record is in this tick, then `RTDEC`/`CATLOGICAL` of the original tick after its last compiled sub-tick.

## Sidecar `<stem>.meta.json`

`meta` (user dict), `noise`, `nqubits`, `nqutrits`, `nrec`, `ndet`, `ntick` (compiled ticks), `nloc`,
`tick_orig[k]` (original tick of compiled tick k), `live_counts[k]` = [live qubits, live qutrits] in compiled tick k,
`live_intervals` (`"Q5"`/`"T3"` -> list of inclusive compiled-tick intervals), `det_tick[d]` (compiled tick of
detector d), `det_tags`, `det_kind`, `rec_kind`, `rec_qudit`, `rate_hist` ([channel, rate, count]),
`ncancelled` (gates removed by SI1000 cancellation), `lut_files`.

## Driver (`run.py`)

```python
from core.run import Engine, read_shots, fidelity, logical_frame, poisson_binomial, stratified, strat_stats
eng = Engine()                                   # (re)builds engine/protosim when a source is newer
eng.zero('x.pir', shots=200)                     # {'violations': 0, 'min_F': ..., 'examples': [...], 'agg': {...}}
agg = eng.direct('x.pir', shots=10**5, seed=1, abort=1, out='x.jsonl')   # aggregate JSON (engine/README.md)
shots = read_shots('x.jsonl')                    # per-shot dicts; 'psi' as a complex array of 2
eng.strat('x.pir', k=2, shots=10**4, out='k2.jsonl', outall=1)
eng.single('x.pir', samples=2, out='bad.jsonl')
tr = eng.trace('x.pir', faults=[(line, target, x, z), ('@123', x, z)], seed=1)   # parsed trace (dict)
F = fidelity(psi_out, a, b)                      # |<omega^2| Xbar^a Zbar^b psi_out>|^2 (spec Sec. 6)
a, b = logical_frame(fx, fz, data_ids, xbar, zbar)
P = poisson_binomial(info['rate_hist'], kmax=10, scale=p_new / p_ref)   # exact P(k faults; p)
S = stratified(rate_hist, f_k, a_k)              # {'P_fail', 'A', 'cond', 'P_k', 'tail'}
```

The engine's outputs (aggregate and per-shot JSON) are documented in `engine/README.md` ("Outputs"). `strat_stats`
turns the per-shot lines of one `strat` run (use `outall=1`) into `a_k` and `f_k`. The k = 0 stratum is
`a_0 = 1`, `f_0 = 0` for a circuit that passes `zero`.

Check of the stratified machinery (colour-code factory of test (b), SD6, p = 3e-4, mean 0.97 faults per shot,
strata k = 1..6 with 4e4 shots each): A = 0.43751 and P_fail = 0.013549 from `stratified`, against a direct run
of 4e5 shots: A = 0.43707 ± 0.00078, P_fail = 0.013673 ± 0.000174.

## Test results (2026-10-03)

* `test_ir.py`: 12 tests pass (noise placement and counts per tick for SD6 and SI1000, liveness with reused
  ancillas, noiseless ops and ticks, SI1000 compile of CX/TSUM/TSUMI/RX/MX/TRX/TMX and H-H / TF-TFI cancellation,
  cancellation blocked by classical control, resonator module/global, merge_1q, offline-block noise and output
  liveness, validation errors, reader round trip and meta sidecar).
* `test_qops.py`: see `engine/README.md`, 0 failures.

## Known limits

* The builder holds the whole circuit in Python objects. Writing a circuit of ~1e5 ops takes seconds.
* `read_pir` returns a flat instruction list. It does not resolve LUT tables or the catalyst code beyond loading
  the JSON.
* No `EM3` model (spec Sec. 3).

## Deviations and decisions (spec sections in brackets)

1. **Time steps** [3, 8]: every integer tick from 0 to the last used tick is a time step. An empty tick is a
   deliberate wait in which live qudits idle (and is kept by the SI1000 compiler, which only deletes sub-ticks that
   its cancellation emptied).
2. **Liveness** [3]: live from the first op, reset or allocation to the last op. Dead between a measurement and a
   following reset or allocation. A qudit never measured stays live until its last op. Offline-block outputs are
   allocated at the block's main tick.
3. **Noiseless ticks** [3]: a tick whose ops are all `noiseless=True`, or flagged by `noiseless_tick`, gets no noise
   at all (no idle, no resonator). The resonator idle is triggered by noisy resets and measurements only.
4. **Cancellation** [3]: `H H`, `TF TFI`, `TFI TF` cancel regardless of noiseless flags. Classical control, decoder
   targets and `CATLOGICAL` (on catalyst data) block cancellation on the qudits they touch, and the `QLINK_FINAL`
   sub-tick blocks it on the `BRANCHQ` qubits (the engine inserts the coset Z^u there in the Z basis).
5. **Offline blocks** [4.7]: the noise pass writes the block's noise itself (block-local ticks, idle and resonator
   rules inside the block, SI1000 compilation inside the block) instead of the generator writing it.
6. **Classical control** [4.6]: `CQZ`/`CQX` run at the start of their tick, before its ops; `RTDEC` and `CATLOGICAL`
   after its ops.
7. **PIR extensions** [4.6]: ops `I`/`TI`. Header lines `OUTERDATA`, `XBAR`, `ZBAR`; `DET` tags `-` when empty.
   `RTDEC` syntax with `TABLE/TARGETS/SYN/REQ` and prefix expressions. Typed `OFFLINE_END` conditions
   (`T|Q nterms coef:rec..`).
8. **Pauli gates** [1]: qubit `X`/`Z` and qutrit Paulis on non-catalyst qutrits are frame operations. On catalyst
   data the qutrit Paulis act on Q (requested by G2) and `TC` applies Ĉ (Q and frame).
9. **SI1000 one-qudit tick merging**: available as `merge_1q=True`, off by default (not in the spec. Thresh's
   production compile uses it). The coordinator should decide.
