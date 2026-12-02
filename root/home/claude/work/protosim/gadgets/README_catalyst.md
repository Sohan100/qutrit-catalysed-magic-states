# Catalyst gadgets (agent G2)

The catalyst side of protosim: preparation of `|omega>_L`, one error-correction round `R_c`, the shift `X_L` and
the final check, for the three Steane-corrected catalysts of the document and for qutrit rotated surface codes.
Spec: `../protosim_spec.md` Sec. 1, 2, 4.3, 4.6, 4.7, 7. Codes: `../codes/README.md`.

## Files

| file | role |
|---|---|
| `catalyst.py` | `Catalyst` class (the API below) |
| `encoders.py` | encoders and four-encoder verified-ancilla factories, ported from `thresh/steane/circuits.py` |
| `luts.py` | lookup tables (`protosim-LUT3-v1`), Python reader `LUT` |
| `luts/<code>_<X\|Z>.json` | dense tables for colour_7_1_3, golay_11_1_5, qr_19_1_6, qsurf 3x3, 5x3, 3x5, 5x5, 7x3 |
| `test_catalyst.py` | zero-noise, single-fault and memory tests (`python3 test_catalyst.py zero\|single\|memory ...`) |
| `g2sim.py` | G2's own test harness: a mock of the builder and a batched qutrit Pauli-frame simulator with reset-gauge randomisation (not the engine) |
| `pirsim.py` | reads E's PIR files into `g2sim`, so the same tests run on E's compiled SD6 and SI1000 circuits |
| `run_memory.py`, `engine_memory.py` | memory runs with `g2sim` and with E's engine, results in `results/memory_*.jsonl` |
| `run_reference.py` | reference numbers for the protocols (correct mode with the correction tick, detect-mode acceptance), `results/reference.jsonl` |
| `summarize_memory.py` | per-round rates (slopes between two R) from the result files, with the thresh references |
| `layout_report.py` | compiled tick layouts per gadget (SD6 and SI1000) from E's writer |

## API

```python
import sys; sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim'); sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim/gadgets')
from core.ir import Circuit, NoiseModel
from catalyst import Catalyst

c = Circuit()
cat = Catalyst(c, 'golay_steane', 'correct', 'SD6')   # kind, mode, noise_kind
t = cat.prepare(0)            # every method takes its first tick and returns the first tick after it
t = cat.ec_round(t)           # one R_c (after each CC layer)
t = cat.shift(t)              # X_L
t = cat.ec_round(t)
t = cat.final_check(t)        # TMX on all data with QLINK_FINAL
cat.data                      # catalyst data qutrits in code order: the CC layer targets
```

* `kind`: `golay_steane` (golay_11_1_5), `qr19_steane` (qr_19_1_6), `colour7_steane` (colour_7_1_3) or
  `qsurf:dX:dZ` (`codes/qsurf_<dX>x<dZ>.json`, written on first use if missing).
* `mode`: `correct` (real-time lookup decoding and a correction tick after every round) or `detect` (every
  syndrome is a PS detector, no correction).
* `noise_kind`: `SD6` or `SI1000`. The circuits are the same for both. E's writer compiles SI1000.
* The constructor allocates all qutrits and calls `circ.set_catalyst(code, data, init='plus')`.

Keyword options (defaults first):

| option | meaning |
|---|---|
| `name='cat'` | prefix of qutrit names and of `QLINK_CAT` group ids (`<name>c<k>`). Use distinct names for several catalysts |
| `set_catalyst=True` | call `set_catalyst` (turn off only if the caller declares the catalyst itself) |
| `cat_prep_cycles=2` | qsurf: syndrome cycles in the preparation (2 is the minimum for fault-tolerant post-selection) |
| `prep_ps=True` | qsurf: the preparation detectors carry `PS` in both modes (a failed preparation restarts only the catalyst) |
| `correction_tick=True` | correct mode: a tick of `TI` gate slots on all data after each decoding. `False` makes the correction a pure frame update (the threshold study's convention) |
| `max_attempts=50` | attempts of each offline factory before the engine flags the shot |
| `noiseless_logical=False` | write the `Z_L` and `X_L` gates with `noiseless=True` (ideal bookkeeping, tests) |
| `confirm='auto'` | qsurf correct mode, how the decoder gate is written: `repeat` (RTDEC `require_zero`, requested from E), `expr` (MODE expressions plus one noiseless constant-1 record, works with E's current builder), `auto` picks `repeat` if the builder accepts it, else `expr`. `none` decodes the raw syndrome of every cycle (not single-fault safe, comparison only) |

Other methods and attributes:

* `cat.groups(m)`: `m` groups of positions for `seq:m` control, none containing a logical support (`m >= 3`).
* `cat.resources()`: qutrit counts (data, ancillas, factories), factory depth and gate counts, ticks per round.
* `cat.final_info()` (also stored in `circ.meta['catalyst']` by `final_check`): code, `x_L`, `H_X`, the Z table and
  the acceptance rule. `cat.decode_final(m)` returns `(lambda, syndrome_zero)` from the final record string (the
  engine's per-shot `fin`). Detect mode: `lambda = x_L . m`. Correct mode: `lambda = x_L . (m + LUT_Z[H_X m])`.
  Accept iff `lambda = 1`.
* `cat.layout`: per gadget call `(name, tick0, tick_end, {tick: description})`.
* `cat.lutX`, `cat.lutZ`: table paths. `cat.code`: the code dict.

Detector tags: `CAT`, the sector `ZS` (from Z-type checks, sees X errors) or `XS` (from X-type checks, sees Z errors),
the stage `CPREP` (preparation), `PASS` (`ec_round`, override with `stage=`) or `FINAL`, and `PS` in detect mode
(and on the qsurf preparation detectors when `prep_ps`). All detectors are type `T`.

## Circuits

Frame conventions are those of `thresh_spec.md` Sec. 1. Ideal `TX/TXI/TZ/TZI` on catalyst data act on Q
(E's engine, `core/API_CHANGES.md` G2.1), so the physical logical gates need no `CATLOGICAL`.

### Steane kinds

* **Factories.** The offline blocks (`encoders.Factory`) are the four-encoder verified `|+>_L` and `|0>_L` of
  thresh Sec. 6, verbatim. The `|+>_L` factory encodes A1..A4, applies `TSUM(A2->A1)` and `TSUM(A4->A3)`, measures
  A2 and A4 with `TMX` (accept iff `H_X m = 0` and `x_L . m = 0` on each), applies `TSUM(A1->A3)`, measures A3 with
  `TM` (accept iff `H_Z m' = 0`) and outputs A1. The `|0>_L` factory is the mirror image. Both take `D + 5` local
  ticks (colour 9, Golay 10, QR-19 15). A block sits at the main tick where its output is first used, so the output
  never idles before use (thresh's just-in-time convention). Each catalyst owns one A and one B factory instance
  (`4n` qutrits each) that every round reuses.
* **prepare** runs an offline `|+>_L` factory whose output block is the catalyst data itself, applies `TZ`/`TZI` on
  `supp(z_L)` (Q goes from `|+>_L` to `|omega>_L`) and then one EC round with stage tag `CPREP`.
* **ec_round** is the thresh EC round: `TSUM(D->A)`, `TM A` with `QLINK_CATBLOCK Z`, `TSUM(B->D)`, `TMX B` with
  `QLINK_CATBLOCK X`. The data syndromes are `s_x = H_Z m_A` and `s_z = -H_X m_B` (thresh README:
  `m_B = z_B - z_D`), one detector per check row. In correct mode `RTDEC LUT3` applies the X table to `s_x` and the
  Z table to `s_z` after the `TMX` tick, and the `TI` correction tick follows. A single fault leaves at most a
  weight-1 residual after its round, and the next round removes it.
* **final_check** measures all data with `TMX` and `QLINK_FINAL`. Its detectors are `H_X m` (PS in detect mode).

### qsurf

* **Cycle.** Six ticks with the thresh schedule: a reset tick (`TR` on Z ancillas, `TRX` on X ancillas), 4 gate
  ticks and a measure tick. Each ancilla measurement is its own op with
  `('CAT', '<name>c<k>', type, {position: coefficient})`, so all `r_X + r_Z` records of a cycle form one `QLINK_CAT`
  group.
* **prepare** puts `TRX` on all data in the first reset tick and runs `cat_prep_cycles` cycles. Its detectors are the
  first cycle's X checks (deterministic for `|+>^n`) and the differences of consecutive cycles. The first cycle's
  Z checks get no detector, because their physical values are random. The gauge fix is `RTDEC LUT3` with the X
  table on the last cycle's Z syndrome, followed by one tick with `TZ`/`TZI` on `supp(z_L)` and `TI` on the other
  data (the gauge-fix gates). Any right inverse would fix the gauge, since a leftover `X_L` acts trivially on
  `|+>_L`. The minimum-weight table also corrects real errors best.
* **ec_round** is one cycle. Each detector is a record minus the previous cycle's record, or the raw record where
  the reference is zero (the Z checks right after the gauge fix). In correct mode the repeat-confirmed lookup
  (below) and the `TI` tick follow.
* **final_check** measures all data with `TMX`. Its detectors are `last X-check record + h . m` per X check (an
  X(h) check records `-h . b`, the data string gives `h . b`).

**qsurf real-time decoder (correct mode).** After cycle k the sector's correction is `LUT[s_k]` if `s_k = s_{k-1}`
(the whole syndrome vector of that sector repeats), else nothing. In the first round after the preparation the Z
sector has reference zero and makes no correction. This is a first version in the sense of spec Sec. 7.2. The raw
lookup fails because a data fault between two gate ticks of a cycle shows only part of its syndrome. A one-cycle
lookup then sends a chain to one boundary, and the next decoding sends the rest to the other boundary, which
completes a logical from one fault. With `confirm='none'` this happens for 442 of 2328 single faults on qsurf 3x3,
588 of 4160 on 5x3 and 766 of 7384 on 5x5. With the repeat condition every single fault is corrected or left for
the next round (tables below), at the cost of up to two rounds of delay before a correction.

## Tick layouts

Gadgets occupy `[tick0, tick_end)`. SD6 form (the IR the builder receives). "res" marks ticks with a noisy
qutrit reset or measurement, where idle data get the SI1000 resonator idle. Factories run in offline blocks, so
their resets and measurements never trigger a resonator idle on the main clock.

| gadget | ticks (SD6) | data in each tick |
|---|---|---|
| Steane `prepare` | 1 + 4 (+1) | `TZ/TZI` on supp(z_L), others idle / then the EC round |
| Steane `ec_round` | 4 (+1) | `TSUM` (data->A) / idle, res (`TM` A) / `TSUM` (B->data) / idle, res (`TMX` B) / [`TI` all] |
| qsurf `prepare` | 6K + 1 | `TRX` all (with ancilla resets), res / 4 gate ticks / idle, res (measure) / per further cycle: idle, res (reset), 4 gate ticks, idle, res (measure) / last tick `TZ/TZI` on supp(z_L) and `TI` on the rest |
| qsurf `ec_round` | 6 (+1) | idle, res (reset) / 4 gate ticks (bulk data in every tick, edge data idle in some) / idle, res (measure) / [`TI` all] |
| `shift` | 1 | `TX/TXI` on supp(x_L), others idle |
| `final_check` | 1 | `TMX` all, res |

`(+1)` is the correction tick of correct mode with `correction_tick=True`. Compiled tick counts from E's writer
(`layout_report.py`, which prints every compiled tick with its data ops):

| gadget | SD6 | SI1000 |
|---|---|---|
| Steane `ec_round`, detect / correct | 4 / 5 | 9 / 10 |
| Steane `prepare`, detect / correct | 5 / 6 | 10 / 11 |
| qsurf `ec_round`, detect / correct | 6 / 7 | 16 / 17 |
| qsurf `prepare` (K = 2) | 13 | 33 |
| `shift` | 1 | 1 |
| `final_check` | 1 | 2 (`TFI`, `TM`) |

The SI1000 Steane round is `[TF A] [TCZ D,A] [TFI A] [TM A] [TF D] [TCZ B,D] [TFI D] [TFI B] [TM B]`, with the data
idle in five sub-ticks and resonator-idle in the two `TM` ticks. thresh merged the two adjacent one-qutrit ticks
`[TFI D] [TFI B]` into one (8 ticks). E's compiler keeps them apart, which adds one `p/10` idle per round on the
data and makes each factory's noise budget 2 to 3% larger (QR-19 `|0>_L`: 992.7p against 973.7p). The suggestion to
merge is in `core/REQUESTS.md`.

## Lookup tables

`protosim-LUT3-v1` (E's reader implements it): `corrects` X (index = data syndrome `s = H_Z a`, apply `x_j += c_j`)
or Z (`s = H_X b`, `z_j += c_j`), `dense` string of `3^r * n` correction trits, little-endian base-3 index. Built
by breadth-first search over the syndrome space with single-qutrit steps, so every entry is a minimum-weight
correction. Tables are odd-symmetric, `LUT[-s] = -LUT[s]`. A wrong correction made from a flipped record is then
undone exactly by the next decoding (ties broken differently could complete a logical). An exhaustive check
confirms that every error of weight at most `t` decodes without a logical error, for all tables.

| table | r | covering radius | syndromes with weight <= t |
|---|---|---|---|
| colour_7_1_3 X / Z | 3 | 2 | 15 of 27 |
| golay_11_1_5 X / Z | 5 | 2 | 243 of 243 (perfect) |
| qr_19_1_6 X / Z | 9 | 5 | 723 of 19683 |
| qsurf_3x3 X / Z | 4 | 3 | 15 of 81 |
| qsurf_5x5 X / Z | 12 | 8 | 835 of 531441 |
| qsurf_7x3 X / Z | 12 / 8 | 8 / 6 | 7167 of 531441 / 31 of 6561 |

Sparse tables (`entries`, default no correction) are written for codes with `r > 13` (qsurf 7x5 and larger).

## Tests

Three independent paths. (1) G2's frame simulator on G2's mock builder. (2) The same simulator on E's PIR files
(`pirsim.py`), which also tests E's noise pass and SI1000 compiler on these circuits. (3) E's engine.

**Zero noise.** `g2sim` randomises every reset gauge (`Z^c` after `TR`, `X^c` after `TRX`), which reproduces the
random ideal outcomes, so a detector that is not deterministic fires (as a sanity check, a detector on one final
record fires in 66 to 75% of shots). All detectors are 0, the final syndrome is 0 and `lambda = 1` for every kind, both modes,
with and without the shift, on the mock and on E's SD6 and SI1000 output. E's engine `zero` mode (300 shots each,
dummy one-qubit outer code because the engine needs a branch bit): 0 violations for golay, qr19, colour7 and
qsurf 3x3, 5x3, 5x5, 7x3, both modes, SD6 and SI1000, with and without the shift.

**Single faults** in the middle EC round of `prepare, 3 rounds, final check` (every Pauli of every location of
that round, including both factories), followed by ideal decoding of the final data frame. In detect mode a fault
counts as bad if no PS detector fires and a logical error remains. In correct mode it counts as bad if a logical
error remains.

| kind | faults in detect mode (SD6 / SI1000) | detect: bad (SD6 / SI1000) | correct: bad (SD6 / SI1000) | correct: max residual weight X/Z |
|---|---|---|---|---|
| golay_steane | 24416 / 31280 | 0 / 0 | 0 / 0 | 0 / 0 |
| qr19_steane | 58656 / 75376 | 0 / 0 | 0 / 0 | 0 / 0 |
| colour7_steane | 12064 / 16656 | 0 / 0 | 0 / 0 | 0 / 0 |
| qsurf:3:3 | 2256 / 3184 | 0 / 0 | 0 / 0 | 2 / 2 |
| qsurf:5:3 | 4040 / 5608 | 0 / 0 | 0 / 0 | 2 / 2 |
| qsurf:5:5 | 7184 / 9840 | 0 / 0 | 0 / 0 | 2 / 2 |
| qsurf:7:3 | 5824 / 8032 | 0 / 0 | 0 / 0 | 2 / 2 |

In detect mode no undetected fault leaves any residual. In correct mode the Steane rounds leave nothing after the
following round. qsurf leaves a pending weight-2 residual (a hook pair or an error waiting for confirmation) that
the next decoding removes. A first SI1000 run showed spurious X logicals for QR-19, colour and qsurf 3x3. They came
from the test reading the data frame after the final `TFI` of the compiled `TMX` (that `TFI` rotates the frame).
The corrected read-off gives the zeros above.

**Memory, SD6, p = 1e-3** (prepare, R rounds, final check, `correction_tick=False` to match thresh). Per-round
rates are slopes between two values of R, which removes the preparation and final-check offsets. thresh values
are its engine (`thresh/steane/engine/steane mem1`) run at the same R with the same estimator.

Units of 1e-4 per round. g2sim gives both types (from the final data frame). The engine gives only the Z type,
because `|omega>_L` is an X_L eigenstate and the final TMX check cannot see X_L.

| kind | source | R pair | shots | eps_X | eps_Z |
|---|---|---|---|---|---|
| golay_steane | thresh engine | 10, 50 | 200000, 200000 | 1.09 +- 0.05 | 1.16 +- 0.05 |
| golay_steane | g2sim, G2 mock | 10, 50 | 120000, 60000 | 1.38 +- 0.10 | 1.06 +- 0.08 |
| golay_steane | g2sim, E builder | 10, 50 | 200000, 100000 | 1.10 +- 0.07 | 1.15 +- 0.06 |
| golay_steane | E engine | 10, 50 | 205000, 100000 | - | 1.13 +- 0.06 |
| qr19_steane | thresh engine | 10, 50 | 200000, 200000 | 0.82 +- 0.04 | 0.81 +- 0.04 |
| qr19_steane | g2sim, G2 mock | 10, 50 | 60000, 40000 | 0.84 +- 0.11 | 0.92 +- 0.09 |
| qr19_steane | g2sim, E builder | 10, 50 | 100000, 60000 | 0.84 +- 0.09 | 0.71 +- 0.07 |
| qr19_steane | E engine | 10, 50 | 250000, 125000 | - | 0.69 +- 0.05 |

The threshold study's production numbers at R = 100 (`concat_summary.json`) are Golay 0.96 / 1.13 and QR-19
0.72 / 0.81 (X / Z, same units). Every row agrees with thresh within 2 sigma except the mock's Golay eps_X (2.8
sigma). The mock and E's builder produce the same 3245 noise locations for that circuit, location by location, and
the E-builder run matches thresh to 0.1 sigma, so I read it as a fluctuation. The engine agrees with g2sim on the
same PIR files. Factory acceptance per attempt (|+> / |0>): Golay 0.789 / 0.789, QR-19 0.489 / 0.495 (thresh
production 0.788 / 0.789 and 0.490 / 0.495).

**Memory, SI1000, p = 1e-3** (E's compile, `g2sim` on E's PIR):

Units of 1e-3 per round.

| kind | source | R pair | shots | eps_X | eps_Z |
|---|---|---|---|---|---|
| golay_steane | thresh engine | 5, 20 | 200000, 200000 | 1.43 +- 0.03 | 1.41 +- 0.03 |
| golay_steane | g2sim, E builder | 5, 20 | 32000, 20000 | 1.37 +- 0.09 | 1.53 +- 0.09 |
| qr19_steane | thresh engine | 5, 20 | 200000, 200000 | 1.13 +- 0.03 | 1.11 +- 0.02 |
| qr19_steane | g2sim, E builder | 5, 20 | 20000, 16000 | 1.41 +- 0.10 | 1.33 +- 0.10 |
| qr19_steane | g2sim, E builder, `merge_1q=True` | 5, 20 | 32000, 20000 | 1.12 +- 0.08 | 1.22 +- 0.08 |

Golay agrees. QR-19 with E's default compile is about 20% above thresh (2.4 and 2.9 sigma). With
`NoiseModel('SI1000', p, merge_1q=True)`, the thresh convention of merging adjacent one-qutrit sub-ticks, it agrees
(1.12 and 1.22 against 1.13 and 1.11), and the factory acceptance moves from 0.412 / 0.405 to 0.422 / 0.411
(|+> / |0>), the thresh values being 0.421 / 0.410. So the excess comes from the compile convention: without merging, each QR-19 factory
has about 190 more idle locations at p/10. Whether production merges is the coordinator's call (spec Sec. 3 does not
merge, thresh did). Golay factory acceptance unmerged: 0.647 / 0.642 (|+> / |0>), thresh 0.650 / 0.646.

**qsurf memory** (correct mode, `confirm` gate, `correction_tick=False`, SD6, `g2sim`). Rates among shots that pass
the post-selected preparation. The thresh surface code number uses space-time BP+OSD over d rounds, a much stronger
decoder than one lookup per cycle.

| kind | p | source | R pair | prep acceptance | eps_X | eps_Z |
|---|---|---|---|---|---|---|
| qsurf:5:5 | 5e-4 | g2sim, G2 mock | 5, 25 | 0.832 | 3.8e-05 +- 0.9e-05 | 5.1e-05 +- 1.0e-05 |
| qsurf:5:5 | 1e-3 | g2sim, G2 mock | 5, 25 | 0.691 | 3.27e-04 +- 0.18e-04 | 3.64e-04 +- 0.19e-04 |
| qsurf:5:5 | 2e-3 | g2sim, G2 mock | 5, 25 | 0.479 | 2.5e-03 +- 0.1e-03 | 2.3e-03 +- 0.1e-03 |
| qsurf:5:5 | 1e-3 | g2sim, E builder | 5, 25 | 0.689 | 3.56e-04 +- 0.18e-04 | 3.41e-04 +- 0.19e-04 |
| qsurf:5:5 | 1e-3 | E engine | 5, 25 | 0.689 | - | 3.20e-04 +- 0.18e-04 |

thresh surface code d = 5 at p = 1e-3 (SD6, BP+OSD over d rounds): 3.6e-05 per round in both bases. The qsurf
catalyst with its one-cycle lookup is about 9 times worse at p = 1e-3 and scales as p^3 between 5e-4 and 2e-3
(local slopes 3.1 and 2.9 for X, 2.9 and 2.6 for Z), which is the d = 5 behaviour (three faults needed). The three
sources at p = 1e-3 run identical circuits (same noise locations) and agree within 1.7 sigma. The rows at 1e-3 pool
two runs per source with different seeds.

**Reference numbers for the protocols** (`run_reference.py`, g2sim, SD6, p = 1e-3, protocol defaults: correction
tick on, `cat_prep_cycles=2`, rounds R = 5 and 25). Correct mode: per-round rates among shots that pass the
preparation. Detect mode: `A(R) = A_0 a^R` fitted through R = 5 and 25, with `a` the acceptance per round and `A_0`
the acceptance of the preparation and the final check. With the correction tick the Steane rates are about 20%
above the thresh-convention rates of the first table.

| kind | correct: eps_X | correct: eps_Z | correct: prep acceptance | detect: acceptance per round | detect: acceptance of preparation and final check |
|---|---|---|---|---|---|
| colour7_steane | 1.25e-03 +- 5.8e-05 | 1.22e-03 +- 5.8e-05 | 1.000 | 0.934 | 0.918 |
| golay_steane | 1.30e-04 +- 1.6e-05 | 1.37e-04 +- 1.3e-05 | 1.000 | 0.896 | 0.880 |
| qr19_steane | 1.13e-04 +- 2.7e-05 | 1.14e-04 +- 1.7e-05 | 1.000 | 0.830 | 0.782 |
| qsurf:3:3 | 1.20e-03 +- 5.2e-05 | 1.40e-03 +- 5.5e-05 | 0.876 | 0.927 | 0.848 |
| qsurf:5:3 | 1.79e-04 +- 1.9e-05 | 2.51e-03 +- 8.0e-05 | 0.800 | 0.881 | 0.763 |
| qsurf:7:3 | 5.47e-05 +- 1.1e-05 | 3.94e-03 +- 1.1e-04 | 0.733 | 0.839 | 0.683 |
| qsurf:5:5 | 5.35e-04 +- 3.5e-05 | 5.19e-04 +- 3.6e-05 | 0.687 | 0.815 | 0.612 |

The rectangular codes show the trade the protocol wants: `qsurf:7:3` makes X-type errors (invisible to the final
check, harmful between the two gates) 20 times rarer than `qsurf:5:5` at a cost of more Z-type errors, which the
final check catches one at a time.

## Limits

* The qsurf correct-mode decoder is a lookup with a repeat condition. It keeps the d = 5 scaling (`p^3`) but its
  prefactor is about 9 times that of space-time BP+OSD. A windowed matching decoder would do better and would need
  engine support.
* The SI1000 circuit forms are the SD6 forms compiled by E. A form written for SI1000 (for example `F|+>_L` from the
  factory and a `TCZ` coupling) would save a tick per round. Not done.
* `resources()` reports structural counts. Factory acceptance and expected attempts come from the engine counters
  at a given p (G2's runs at p = 1e-3, per attempt: Golay 0.789 SD6 and about 0.645 SI1000, QR-19 about 0.49 SD6
  and 0.41 SI1000).
* Codes with more than 13 syndrome trits per sector get sparse lookup tables (weight <= 3 entries, no correction
  otherwise).

## Deviations from the spec and decisions

1. qsurf correct mode uses the repeat-confirmed lookup, not a plain lookup on the cycle difference. The plain lookup
   is not single-fault safe (numbers above). The spec allows a first version and asks to document it.
2. qsurf detectors are cycle differences in both modes (non-PS in correct mode). In correct mode a correction makes
   the next difference fire too. For strict post-selection this changes nothing, since the detector set spans the
   same space as the raw syndromes.
3. Steane correct mode keeps one detector per syndrome trit (non-PS), so the strict policy sees every nonzero
   syndrome.
4. `cat_prep_cycles` defaults to 2 and qsurf preparation detectors are PS in both modes (spec Sec. 6 restarts a
   failed catalyst preparation).
5. The Steane preparation's `|+>_L` factory writes its output block directly onto the catalyst data.
6. `seq:m` groups need `m >= 3`: for `m <= 2` some group always contains a logical support (cleaning lemma).
7. Lookup tables are odd-symmetric (above).
8. Found in E's writer (reported, now fixed by E): the live set dropped a qudit that is measured and reset in
   consecutive sub-ticks, so reused syndrome ancillas lost their idle noise (qsurf 5x5 test: 64 of 1334 locations).
   The same affected G1's outer-code ancillas. After the fix my mock and E's builder give identical location sets
   for every circuit compared (Golay, qsurf 5x5 and 7x3). All E-builder and engine qsurf numbers above were taken
   after the fix. For the Steane kinds the bug had no effect.

## Requests to agent E (core/REQUESTS.md) and their status

All done by E (`core/API_CHANGES.md`, afternoon of 2026-10-03): items 1 to 9, `require_zero` (10) and empty
forms (11), the liveness fix, and `NoiseModel('SI1000', p, merge_1q=True)` as an option (default off, as spec
Sec. 3 says, so the coordinator decides). With E's current builder `confirm='auto'` selects `require_zero`. The
`expr` encoding stays available and gave identical single-fault results.
