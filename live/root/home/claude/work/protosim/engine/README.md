# engine/ : protosim, exact hybrid simulation by frames and branches (agent E)

Spec: `../protosim_spec.md` Sec. 4. Input format (PIR) and builder: `../core/README.md`. Trace format for the
validator: `../core/TRACE_FORMAT.md`. Agent interface notes: `../core/API_CHANGES.md`.

## Build and run

```
g++ -O3 -march=native -std=c++17 -o engine/protosim engine/protosim.cpp      # about 12 s, no dependencies
engine/protosim <file.pir> <mode> key=value ...
```

`core/run.py` rebuilds the binary when a source file is newer (`core.run.build()`), wraps every mode and reads
the outputs.

| mode | what it does | keys (defaults) |
|---|---|---|
| `info` | circuit sizes, rate histogram | |
| `zero` | noiseless shots with all random ideal outcomes drawn. Checks every detector = 0, final syndrome 0 and λ = 1, strict F = 1 (if `XBAR`/`ZBAR` given), no unsupported shot. Exit code 1 and up to 20 examples on violations | `shots=100 seed=1 out=` |
| `direct` | Monte Carlo, every noise location independent (geometric skipping per rate class). Offline blocks resampled per attempt | `shots=1000 seed=1 abort=0 out= outall=0 maxsec= rt=1` |
| `strat` | exactly `k` locations fire per shot: k distinct locations with probability ∝ Π o_i (o_i = r_i/(1-r_i)), by drawing k with replacement ∝ o_i and rejecting repeats. Pauli from the channel's conditional distribution. Not allowed with offline blocks. Prints `rate_hist` | `k=1 shots seed abort out outall maxsec` |
| `single` | every main location x every Pauli of its channel, one fault per shot, `samples` shots each (different random ideal outcomes). Writes the faults that end strict-accepted with F < 1-1e-9 (or every shot with `dump=1`) | `samples=2 out= dump=0 loc_lo loc_hi maxsec abort=0` |
| `trace` | one shot with a fault list, prints every record, random choice and probability (validator) | `faults= seed=1 abort=0 out=` |
| `qtest` | runs a script of Q operations and dumps Q after each (unit tests, `core/tests/test_qops.py`) | `seed` |

Common keys: `lazy_min=0` (expand a Ĉ on a set at the layer when min(|B|, n2-|B|) <= lazy_min. 0 = never),
`expand_fallback=4` (at a measurement whose window is not full), `max_work=2e8` (cost cap of the rare general paths.
beyond it the shot is `unsupported`), `fullmode=1` (disable the zero-phase skipping, for checks).

### Outputs

Aggregate (stdout, one JSON object): `{"agg": {"mode", "shots", "counts": {accepted, completed, aborted,
unsupported, offline_fail}, "seconds", "shots_per_s", "abort_hist": {tick: count}, "unsupported": {reason: count},
"n_F", "sum_infid", "sum_infid2" (over strict-accepted shots with F), "nfired_total", "offline_attempts",
"lut_miss", "q_expansions", "q_lazy_resolved"}, "k", "nloc_main", "rate_hist": [[rate, count], ...]}`.

Per shot (`out=`, JSON lines. Aborted shots only with `outall=1`):

| key | meaning |
|---|---|
| `s` | shot index |
| `st` | `accepted` (no detector fired, final TMX record has zero H_X syndrome and λ = x_L·record = 1), `completed`, `aborted` (a `PS` detector fired with `abort=1`), `unsupported`, `offline_fail` |
| `nf` | number of fired noise locations (of the accepted attempt for offline blocks) |
| `at` | main tick of the first firing PS detector (aborted shots), else -1 |
| `det` | ids of all fired detectors (up to the abort) |
| `fx`, `fz` | final qubit frame bits on `OUTERDATA` qubits, in that order |
| `fin` | raw final TMX record string (code order) |
| `lam`, `fs0` | x_L·`fin` mod 3. 1 if H_X `fin` = 0 |
| `psi` | ψ_out = [re0, im0, re1, im1] in the basis {|Ψ⟩, Z̄|Ψ⟩} |
| `F` | strict-policy fidelity \|⟨ω²\| X̄^a Z̄^b ψ_out⟩\|², (a, b) = (fx·zbar, fz·xbar), if `XBAR`/`ZBAR` are in the PIR |
| `rt` | `[[decoder id, [qubits flipped]], ...]` for LUT2/REPMAJ calls that changed the frame |
| `why` | reason of an `unsupported` shot |

The per-shot frame is the frame after the whole circuit, so it includes the ideal final round and every decoder
and the coset Z^u of the final check (spec 4.3.7).

## How it works

### State (spec 4.1)

* Qubit frame `qx, qz` (bytes), qutrit frame `tx, tz` (bytes mod 3), records (bytes).
* Q: `2^w` branches, each pointing to a shared class dictionary `{σ: ψ ∈ C^3}` (copy on write, a pool
  that is garbage-collected). σ = (σ_x, σ_z) is packed into 32 bits as Z3 bit planes. Σ_x = H_Z' a and σ_z = H_X' b
  with H_Z', H_X' the RREF of the check matrices. The canonical representative a(σ_x) puts σ_x on the pivot
  columns of H_Z' (pdep), b(σ_z) likewise. `init` gives ψ = (1,1,1)/√3 or (1,ω,ω²)/√3 in every branch, normalized
  so that Σ_v ‖φ_v‖² = 1.
* A pending common Ĉ_B (`lazyB`, a bit mask): the true catalyst state is Ĉ_B · (stored Q).

### Operations on Q (spec 4.3), all exact

* Pauli X̂(a)Ẑ(b) on a class entry: σ' = σ + (H_Z' a, H_X' b), Δa = a + a(σ_x) − a(σ'_x), Δb likewise,
  logical action X_L^ℓ Z_L^m with ℓ = Δa·z_L, m = Δb·x_L, phase ω^{b·a(σ_x) − b(σ'_z)·Δa}. Under a pending Ĉ_B the
  Pauli is first conjugated (negated on B).
* Ĉ_L: σ → −σ, ψ_j → ψ_{−j}. Branch-dependent Ĉ_L is cached as an involution between dictionaries.
* Ĉ on a set B: composed into `lazyB`. Resolution at the next linked measurement:
  1. **coset method** (default) when the linked measurements up to the next Q event span the full syndrome space
     (a "window", computed when the PIR is loaded). For an entry E_σ|code ψ⟩, Ĉ_B E_σ = E_σ^B Ĉ_B, and with K_B the
     zero-syndrome Paulis on B = S_B × ⟨λ_X, λ_Z⟩ (stabilizer part and the logical representatives contained in B):
     Π_τ Ĉ_B|code ψ⟩ = 3^{−|B|}|S_B| ω^{2a0·b0} X̂(a0)Ẑ(b0)|code(N(μ,ν)ψ)⟩, N = Σ_{α,β} ω^{αμ+2βν+2αβ} X^αZ^β,
     μ = λ_X·b0, ν = a0·λ_Z, valid iff a0 ⊥ S_B^Z and b0 ⊥ S_B^X. The outcome is sampled by drawing an entry
     (∝ multiplicity × norm), (μ, ν) ∝ ‖Nψ‖², and a0, b0 uniformly in their affine solution spaces. The exact joint
     probability of the outcome over all dictionaries is then computed, and with several classes in one dictionary
     the proposal is accepted with probability p/(n_max q) (Cauchy–Schwarz bound), which makes it exact.
     |B| > n2/2 uses Ĉ_B = Ĉ_L Ĉ_{B^c}.
  2. **expansion** Ĉ_B = 3^{−|B|} Σ ω^{2a·b} X̂(a)Ẑ(b) when the window is not full and min(|B|, n2−|B|) ≤ 4
     (or at the layer with `lazy_min`).
  3. **string method** otherwise (window not full, Z-type checks measured): each σ_x coset of a dictionary is
     written as amplitudes over its 3^{rX+1} computational strings (base-3 FFT over σ_z), Ĉ_B permutes the strings,
     the outcome is sampled from the string weights and the chosen cosets are transformed back.
* Joint measurement of check functionals (CAT groups, CATBLOCK): outcome sampled with P = Σ_v ‖Π φ_v‖², every
  branch projected and renormalized jointly. CATBLOCK records are a(σ_x) + c (Z) or −b(σ_z) + c' (X) with c uniform
  in ker H_Z (ker H_X), in the free-column basis.
* OUTX (spec 4.3.6): ⟨S⟩ = Σ_v ⟨φ_{v⊕mask}|φ_v⟩ from cached dictionary inner products, update
  φ_v ← (φ_v ± φ_{v⊕mask})/2, renormalized.
* Final check (spec 4.3.7): with one class per dictionary, (σ_z, λ) is sampled from Σ|ψ̃(λ)|²/3 and m uniformly
  in that slice. With several classes, (σ_z, λ) is still sampled from the class weights (no interference at that
  level, by Parseval), then the remaining string coordinates d from |Σ_σx ω^{−d·σ_x} g(σ_x)|², which depends on d
  only through d·(σ_x − σ_x0) for the σ_x present: the engine samples those projections (3^{dim span} values)
  and d uniformly in the fibre. Then γ_v = ⟨m|φ_v⟩, the Walsh transform ĝ(u), the coset {u, u⊕1} with u_0 = 0,
  Z^u added to the `BRANCHQ` frames, ψ_out = (ĝ(u), ĝ(u⊕1))/norm. A pending Ĉ_B only negates m on B.

### CC layers (spec 4.4)

At the first `CC` of a layer the catalyst data frame is folded into Q. At each `CC r q t` the control's frame bit
x_q is recorded (X1) and the frame on t since the fold is moved into a pending Pauli. At the next Q event (or a CC
with another bit or a repeated target, or the end of the circuit) the layer closes: Ĉ_{X1} is composed into the
pending set, Ĉ_L is applied to branches with v_r = 1, and the pending Paulis to every branch with sign
(−1)^{v_r ⊕ [t ∈ X1]} (conjugated by the pending set). Faults on t after its CC stay in the frame. Q events:
CC, linked measurements (`OUTX` only with a nonzero mask), `CATLOGICAL`, `TX/TXI/TZ/TZI/TC` on catalyst data.

### Ideal outcomes and frames

Unlinked records have ideal value 0 (spec 4.5). Linked ones get it from Q. Pauli gates on qubits and on
non-catalyst qutrits are frame operations. On catalyst data `TX/TXI/TZ/TZI` act on Q and `TC` applies Ĉ on that
set (Q) and negates the frame. `CATLOGICAL CL` is the noiseless physical Ĉ on all catalyst data (Q and frame).
`XL`/`ZL` act on Q. `RTDEC` corrections and `CQZ`/`CQX` are frame updates.

### Speed: the zero phase

Before the first fault (and while no frame-changing event happened) the frame is identically zero, so the engine
jumps from Q event to Q event (CC, linked measurements, decoders, classical control, offline blocks, Pauli gates)
and to the first firing noise location, skipping every other instruction. After that it executes everything.
`fullmode=1` turns this off. Per-shot outputs are bit-identical with and without it (checked on the synthetic
benchmarks and on all 46 circuits of `protocols/tests_out/`, abort 0 and 1).

## Tests (numbers from 2026-10-03)

| test | script | result |
|---|---|---|
| (a) bare factory, trivial [[1,1,1]]_3, one qubit | `engine/tests/run_engine_tests.py` | F = 1 − 1e−16, λ = 1 noiselessly. Forced X̂ on the catalyst between the gates: output exactly \|ω⟩ (F = 0.25), λ = 1 |
| (b) encoded factory, colour [[7,1,3]]_3, 2-qubit outer code (X1X2, Z̄ = Z1Z2), spatial control, one reused ancilla qutrit | same | `zero` 200 shots: 0 violations, F = 1 (NONE, SD6 and SI1000 files) |
| (c) every Q operation against explicit 3^n vectors | `core/tests/test_qops.py` | spec Sec. 1 identities checked numerically. Random scripts of Paulis, branch Paulis, Ĉ_L, Ĉ on sets (expansion, string method, coset method), partial and full measurements, OUTX and the final check, on triv [[1,1,1]], toy [[4,1,2]], colour (w = 2, 3) and Golay (w = 1, 2): about 2000 operations in 80 scripts, 0 failures |
| (d) noise passes | `core/tests/test_ir.py` | 12 tests pass (placement and counts per tick, liveness, noiseless, SI1000 compile and cancellation, blocking by classical control, resonator module/global, merge_1q, offline block noise, reader) |
| (e) speed, synthetic set-3-sized circuit (76 qubits, qsurf_3x5 + 14 ancillas, 10 layers each followed by a cycle, strict PS) | `engine/tests/run_engine_tests.py` (circuit `core/tests/circuits.py: bench_set3`) | p = 1e−3, abort = 1, one core: 123k shots/s (SD6, 223 ticks, 15257 locations), 100k shots/s (SI1000, 525 ticks, 38460 locations). Abort = 0: 11.5k / 8.5k shots/s |
| G2's catalyst gadgets (Steane factories as offline blocks, LUT3, qsurf cycles) | | `zero` 0 violations for colour7/golay Steane and qsurf 3x5, correct and detect, SD6 and SI1000 |
| G1's protocols (`protocols/tests_out`, 46 circuits) | | `zero` 0 violations. Skip vs full identical |
| independent dense simulator (agent V) | `validate/compare.py` | V's `_full` runs (19 instances, all fault classes of spec Sec. 5, 2026-10-03 ~12:10): 10999 runs, 10999 agree, 0 open disagreements. E's own run of V's harness after the coset-method change (4 instances): 1037/1037 agree, the `CATWIN` path ran in all 96 fan-out-source runs |
| stratified vs direct | `core/README.md` | colour factory, p = 3e-4: A = 0.43751 / 0.43707 ± 0.00078, P_fail = 0.013549 / 0.013673 ± 0.000174 |
| w up to 16 | | phase-flip column of w qubits + colour catalyst: `zero` exact (F = 1) for w = 4, 10, 16. 19k shots/s at w = 10, 180 shots/s at w = 16 (abort = 0) |

Speed on G1's circuits (SD6, p = 1e−3, shots/s on one core, loaded machine): set-3 baseline 39k (abort=1) / 3.9k
(abort=0), set-3 jit qsurf53 82k / 9.2k, set-2 baseline 219k / 1.2k, set-1 baseline 9.1k / 4.6k.

## Limits

* n2 ≤ 32 catalyst qutrits (one 32-bit word per Z3 plane), rZ + rX ≤ 31. W ≤ 16 branch bits (memory 2^w ints per
  shot, time ∝ 2^w at every branch-dependent operation: fine up to w ≈ 10, slow at w = 16).
* Records, detectors and qudits: limited by memory only (the PIR is held in memory).
* A pending Ĉ_B measured by a window that does not span the full syndrome space and contains only X-type checks
  is handled by expansion if min(|B|, n2−|B|) ≤ 6, else the shot is `unsupported` (never seen in the protocols).
  The general paths are capped by `max_work`. Shots beyond it are `unsupported` and counted, never dropped.
* Offline blocks are not allowed in `strat` and `single` (spec 4.7).
* Floating point: Q amplitudes are double precision. Entries below 1e−26 of a dictionary's norm are dropped
  after merges (numerical zeros from exact cancellations).

## Deviations from the spec

1. **Ĉ on a set**: the spec recommends expansion for min(|B|, n2−|B|) ≤ 4 and the lazy coset method otherwise. The
   engine keeps every set lazy and uses the coset method whenever the next linked measurements span the full
   syndrome space, falling back to expansion (≤ 4) or the exact string method. Same results, much faster
   (expansions cost 9^|B| per class and dictionary). `lazy_min=4` restores the spec's rule.
2. **Trace**: a lazy resolution over a window is reported as one `CATWIN` choice (joint probability of all its
   records) instead of separate `CAT`/`CATBLOCK` choices.
3. **CQZ/CQX** execute at the start of their tick (before its ops); `RTDEC` and `CATLOGICAL` after the ops.
4. **CATLOGICAL CL** is the physical noiseless Ĉ on every catalyst qutrit (also conjugates the frame), as V
   proposed. The spec's "ideal logical op on Q" is ambiguous when the frame is nonzero.
5. **Accepted** (strict) requires that no detector at all fired, not only PS ones, as in spec Sec. 6 `strict`.
6. Qubit `X`/`Z` gates are frame operations (an unlinked record after an `X` gate reads 1).
