# Exact-T simulation of magic state cultivation (agent C)

Read COMMON.md first. Goal: a direct Monte Carlo sampler for GSJ's end-to-end cultivation with real T gates, for
d1 = 3 and d1 = 5, under two noise models, that returns for every attempt whether it is accepted, its complementary
gap, and the exact output fidelity with the ideal T state.

## Circuits
```
import sys; sys.path.insert(0, '@QCAT_ROOT@/root/tmp/claude-0/scratch/gsj/magic-state-cultivation/src')
import cultiv, gen
c = cultiv.make_end2end_cultivation_circuit(dcolor=d1, dsurface=15, basis='Y', r_growing=d1, r_end=5,
                                             inject_style='unitary')
```
This is GSJ's S-proxy circuit: every `S` stands for T and every `S_DAG` for T^dagger (their VecInterceptSampler maps
S -> T and S_DAG -> T^dagger at turns = 0.25). In the css gate set the T-proxy layers sit at ticks 10 (one qubit,
the injection), 26 (7 qubits) and 38 (7 qubits) for d1 = 3, plus 70 (19) and 88 (19) for d1 = 5. Everything after the
last T layer (the escape into the 15x15 grafted matchable code, about 454 or 463 qubits) is Clifford. The circuit ends
with one noiseless MPP that measures every stabilizer and the logical Y_L (first product group). OBSERVABLE_INCLUDE(0)
collects 5 cultivation records (the cat-check outcomes), 116 escape records and the final Y_L.

Noise models, as GSJ's tools/make_circuits does it:
* "uniform" (our SD6 comparison): the css circuit with
  `gen.NoiseModel.uniform_depolarizing(p).noisy_circuit_skipping_mpp_boundaries(c)`. The T gate keeps the
  single-qubit depolarizing channel that follows the S proxy.
* "SI1000": `gen.transpile_to_z_basis_interaction_circuit(c)` then `gen.NoiseModel.si1000(p)`. The transpiler fuses
  the S proxies into neighbouring single-qubit rotations (C_XYZ, SQRT_X, ...), so the T positions are lost. You must
  produce an SI1000 circuit in which every T is known exactly. Preferred: keep GSJ's transpiled circuit and noise
  exactly as they are, and for each fused gate that contains a T proxy, write the fused rotation as
  (Clifford U_after) T^{+-1} (Clifford U_before) and treat the T as a noiseless virtual rotation inside that gate
  (the fused gate keeps its single noise channel). Verify the decomposition with tableau algebra (the S-proxy
  version must reproduce GSJ's fused Clifford exactly). Report the noise budget compared with GSJ's transpiled
  circuit (they must be identical).

## Why the frame method is exact
Fix one sample of Pauli faults. Push the faults to the end of the circuit as a Pauli frame. Through Clifford gates the
frame transforms as usual. Through a T gate, T X = X T^dagger and T Y = Y T^dagger up to phase, and T Z = Z T. So the
frame passes through unchanged, and at every T location where the frame has an X or Y component on that qubit the
ideal gate is replaced by its inverse. Let tau be the set of these flipped locations (for a fused SI1000 rotation the
test is anticommutation of the frame with the rotation axis). Then exactly

    noisy measurement record = ideal record of C(tau)  xor  frame flips f,

where C(tau) is the noiseless circuit with T <-> T^dagger at the locations in tau and its record is drawn from the
Born rule. The frame flips f, the frame at the end and tau come from stim.FlipSimulator on the noisy circuit with
every T proxy removed (T acts as identity on frames), `disable_stabilizer_randomization=True`, run in segments split
at the T layers so that `peek_pauli_flips()` gives the frame at each T layer.

* tau empty (most shots): C(empty) is the ideal T circuit, all its detectors are 0 and its output is the ideal T
  state. So detectors = frame detector flips, and the output is the ideal state with a residual logical Pauli.
* tau not empty: C(tau) differs from the ideal circuit by S^dagger (or S) insertions, which are Clifford, and the
  output can be a superposition. Simulate C(tau) exactly (see below), add the frame flips, then postselect and decode.

## Logical observables and the residual Pauli
The fidelity of a T state with a residual Pauli is 1 for I, 1/2 for X and Y, 0 for Z, so one observable (Y_L) is not
enough. We need the flips of two logical observables, Xbar and Zbar of the final code, each with its own set of
measurement records that the protocol uses as its Pauli frame correction. GSJ's Y_L record set c is the sum of the
two. Find the split from the circuit, for example with `stim.Circuit.solve_flow_measurements` on the escape part for
the flows (colour-code Xbar at the cut) -> (final Xbar product) and (colour-code Zbar) -> (final Zbar product), and
put the cultivation check records with Xbar (a -1 outcome of the H_XY check leaves Z_L|T>, corrected by Z_L, which
flips Xbar and Y_L). Check the split three ways: a xor b = c on the escape records, the Xbar observable is
deterministic in the T->identity circuit with the |+> injection, and on tau-empty shots the decoder below predicts the
frame's Xbar and Zbar flips in the vast majority of low-noise accepted shots.

Frame flips of the observables: [final frame anticommutes with the Xbar product] xor a.f, and likewise for Zbar.

## Decoder
Use GSJ's own decoder, cultiv._decoding._desaturation_sampler.CompiledDesaturationSampler.from_task on the noisy
S-proxy circuit (same detectors and same order as the T circuit). It postselects the cultivation detectors and the
ablated colour-code detectors, and decodes the rest by matching with a complementary gap, but only for Y_L. Split its
observable by sector. Every edge of its matchable DEM belongs to X-basis or Z-basis detectors (GSJ's coordinate
annotation coords[4]). An edge on X-basis detectors is a Z-type error, so its Y_L flip is an Xbar flip. An edge on
Z-basis detectors flips Zbar. Use two observable detectors and decode three times per shot (Xbar on, Zbar on, both
off) to get the predictions and the sector gaps gX, gZ. The acceptance gap is min(gX, gZ), which equals GSJ's Y_L
gap when the sectors decouple. Unit test: on detector samples of the S-proxy circuit, min(gX, gZ) equals GSJ's gap.

## Exact simulation of C(tau)
Recommended: a stabilizer-frame simulator with a small dense magic register. The state is C (|psi> on register
qubits) (|0> on the rest), with C a Clifford frame (a stim.Tableau or your own symplectic matrix with signs) and psi a
dense vector on k register qubits.
* Clifford gate G: update the frame only.
* T on qubit q: P = C^dagger Z_q C. If P is diagonal on the non-register qubits (Z or I there), apply
  exp(-+ i pi/8 P_reg) to psi. If not, use CNOTs among non-register qubits (they fix |0...0>) to reduce P's X part
  there to a single qubit j, promote j into the register (psi -> psi tensor |0>), then rotate.
* Measuring a Pauli M: P = C^dagger M C. If P has an X or Y part on a non-register qubit, the outcome is uniform and
  the post-measurement state is a Clifford image of the old one, absorbed into the frame. Otherwise measure P_reg on
  psi (Born rule), project, and demote register qubits that become fixed.
* Resets are measurements followed by a Pauli correction.
For the ideal cultivation circuit the register stays small: at most the number of independent X syndromes of the
colour code plus one logical qubit, about 4 for d1 = 3 and 10 to 14 for d1 = 5. Check it.

Part B (the escape) has hundreds of qubits. Two exact options, pick one and justify it:
1. Run the whole of C(tau) in the frame simulator (the escape adds no T gate, so the register does not grow), and at
   the end read the logical Bloch vector with the record corrections.
2. Run only the cultivation part on the patch qubits, then use the detecting regions of the escape detectors and of
   Xbar, Zbar at the cut (Pauli operators on the patch, from stim, with signs fixed on a stabilizer reference state):
   project the patch state onto the joint eigenspace of the detector regions (Born rule) to get the escape
   detectors' ideal values, and read the logical Bloch vector from the expectations of the Xbar and Zbar regions.

Output state and fidelity: logical Bloch vector b of the ideal C(tau) output given its records, with the protocol's
record corrections. The residual flips (frame xor decoder prediction) flip the signs of b_x, b_y, b_z as Xbar, Ybar,
Zbar anticommute with them. F = (1 + b . b_target) / 2, with b_target the Bloch vector of the ideal output of C(empty),
computed with the same code. It must be a T-type state.

Prefilter (to keep the exact simulator for the rare shots that need it): a tau shot can only be accepted if the frame's
flips on the postselected detectors lie in the GF(2) span of the detector patterns of single Z insertions at the
locations in tau and at every later T location (precompute these patterns once with stim). Shots that fail the test
are rejected with certainty.

## Validation (required before production)
1. The frame simulator against a dense state vector (GSJ's latte.vec_sim.VecSim or your own) on random small
   Clifford+T circuits with mid-circuit measurements: outcome probabilities and final states agree to 1e-10.
2. The whole pipeline on GSJ's inject[unitary]+cultivate circuit (no escape) for d1 = 3 under uniform noise at
   p = 2e-3 and 5e-3 against GSJ's VecInterceptSampler (turns = 0.25), which is a full noisy state-vector run of the
   same circuit. For that circuit the error rate of the T-basis measurement equals the mean infidelity of accepted
   shots, so compare acceptance and sum(1 - F) / N_acc within two standard errors on about 1e5 shots each.
3. The ideal end-to-end circuit (no noise, tau empty) gives all detectors 0 and b = b_target, for d1 = 3 and 5.
4. The sector-split decoder reproduces GSJ's gap (above).

## Production (deliver scripts, do not run them at scale)
Points: d1 in {3, 5}, noise in {uniform, SI1000}, p in {5e-4, 1e-3, 2e-3, 3e-3}. Output per chunk, as npz in
@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/cult_exact/<noise>_d<d1>_p<p>_s<seed>.npz with n_total (attempts), and for accepted shots
gap (dB), F, n_tau (size of tau), exact (bool, shot went through the exact simulator). Report the speed per core and
how many shots per point the 2-core machine can afford in about 6 hours per point at p = 1e-3.
