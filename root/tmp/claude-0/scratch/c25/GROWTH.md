# Growth and hand-off, simulated exactly (agents G3 and G12)

Read COMMON.md first. Today every pass PIR ends with a noiseless "ideal final round" of the outer code (detectors
tagged OUT,XS,FINAL and OUT,ZS,FINAL in runs/pir/<design>_<noise>_<p>.pir), and the decoders use it. v9 then added a
separately simulated escape stage from a perfect input and combined the two with a model. Sohan wants the version
with growth simulated as one protocol: no ideal round between the pass and the growth or hand-off, a noisy growth or
hand-off circuit, 5 noisy rounds of the 15x15 rotated surface code, then an ideal final readout of the 15x15 code
(that last ideal readout is the standard way to define the logical error of a memory and is allowed).

## Sequential exact composition (use this, it reuses the existing pass shots)
After the last noisy outer round of the pass, the catalyst has been measured out and the only remaining quantum
information is the outer code: its logical state psi (exact, from the engine record, 2 complex numbers on the basis
|+>_L, |->_L) and a Pauli frame on its data (fx, fz in the record, the frame after the last noisy round, since the
ideal round adds no noise). Everything after that point is a Clifford circuit with Pauli noise on qubits. So for each
pass shot we can continue it exactly in stim:
1. Read from the record: the fired detectors, fx, fz, psi, and the catalyst-side acceptance data (aborted or not,
   final catalyst syndrome, lambda, flags), exactly as the production decoders read them (post/soft.py SoftAnalyzer,
   post/bbpass.py, scratch scripts t60t.py, t60b.py).
2. The last noisy round's measurement flip of each outer stabilizer s is m_last(s) = D_final(s) xor synd_s(fx, fz),
   where D_final(s) is the shot's FINAL detector of s (ideal readout vs last noisy round). Verify this identity on the
   PIR (how the FINAL detectors are defined) before relying on it.
3. Start the growth or hand-off circuit in stim with the frame (fx, fz) injected on the outer data at time 0
   (stim.FlipSimulator, broadcast_pauli_errors with per-shot masks, batches of a few thousand shots), with the
   circuit's own noise. Detectors that compare a first measurement of an old outer stabilizer with its previous value
   must use m_last(s) as that previous value, not an ideal reference.
4. Decode, apply the acceptance rule, and compute the exact fidelity from psi and the residual logical Pauli, with
   the conventions of post/decoders.py (fidelity(psi, a, b), output state X^a Z^b psi, target |omega^2>). First check
   on the no-growth case that recomputing F from psi, the frame and the pass decoder's correction reproduces the F in
   the decoded npz files exactly.
5. N_total counts every pass attempt (agg.shots of the engine json), so yields include the pass, the growth and the
   hand-off.

Volume per accepted output: (pass qudit-rounds per attempt, from the vol.json or volf.json of the chunks, plus the
growth or hand-off qubit-rounds per pass-accepted attempt) / A. Report the growth or hand-off qubit count and depth.

Noise: use the noise model of the pass (protosim core/ir.NoiseModel for SI1000 or SD6, as protocols/escape.py does,
then post/pir2stim.pir_to_stim), so the growth or hand-off is under exactly the same model as the pass.

## Agent G3: set 3 growth (designs dev17l 7x7 and dev18j 9x7 under SI1000, dev22q 7x7 and dev22j 9x7 under SD6,
## s3a under SI1000 and s3as under SD6)
Growth geometry: protocols/escape.py build_escape (patch S at rows 0..R0-1, columns 0..C0-1 of a DxD rotated surface
code, new data right of S in |+>, below S in |0>, Zbar = Z on column c0, Xbar = X on row 0, D = 15, 5 noisy rounds,
ideal readout). Get R0, C0, the data ordering of the fx/fz strings and c0 from gadgets/outer.py and the
<pir>.meta.json / outer.json of each design. The v9 escape used esc_start '7x7' for dev17l and dev22q and '9x7' for
dev18j, dev22j and s3a.

Decoding with growth: the decoder of the protocol with growth must see the pass's outer-code history and the growth's
history together. Preferred: one matching decoder per sector with a complementary gap on the joint detector error
model, built by concatenating the pass's stim mirror (post/mirror.py build_mirror, the circuit the production
decoders use, with its FINAL ideal round removed) and the growth circuit, with the catalyst-side detectors and lambda
handled as the production policy does (postselected). Acceptance: the pass's catalyst-side checks, then a cut on the
joint gap. Before trusting it, compare this matching decoder on the pass alone (with its ideal round) against the
production LiftGap2 numbers (failure counts at equal yield on the same shots), and report the difference. If you can
run LiftGap2 itself on the joint model at a usable speed, report that too.

Validation: (a) the growth alone from a perfect patch reproduces the v9 escape statistics (runs/escape/mc_*.npz and
runs/escape_results.jsonl: acceptance and failures per gap cut) for the same noise point, (b) the F identity of step 4,
(c) with noise switched off in the growth, the joint pipeline reproduces the pass-only fidelities of the same shots.

Points: p in {5e-4, 1e-3, 2e-3} (all existing pass chunks of those designs, c17/prod, c23/prod and c25/prod). The
growth part is a stim simulation, so process every existing chunk. Output per chunk:
@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/<design>.<noise>.<p>.s<seed>.npz with n_total and, for shots that pass the
catalyst-side checks, the joint gap, F, and the pass-only gap for reference.

## Agent G12: fault tolerant hand-off for sets 1 and 2
Source codes: set 1, Shor [[49,1,7]] (design set1_baseline, strict policy: a shot is accepted only if no detector
fires, the final syndrome is zero and lambda = 1). Sets 2a and 2b, BB [[42,6,6]], logical qubit 1 carries the magic
state, Zbar_1 = Z on qubits 9, 10, 11, 33, 34, 35 (designs s2qj for 2a, s2k for 2b; decoder post/bbpass.py).

Design a fault tolerant one-bit teleportation into a 15x15 rotated surface code, as follows:
1. Prepare the 15x15 code in |+>_L (data in |+>, noisy stabilizer rounds).
2. Measure Zbar_src Zbar_surf r times with Shor-style cat states (a verified GHZ state on |Zbar_src| + 15 ancillas,
   CZ from cat qubit i to data qubit i, X readout of the cat, parity), with one stabilizer round of both codes between
   repetitions. Choose r and the cat verification so that the hand-off does not lower the fault distance of the pass
   (6 for BB, 7 for Shor). Pick the cheapest construction that achieves this, and say why it does.
3. Read Xbar_src destructively: X readout of every source data qubit, with the source's X checks recomputed from it.
4. Pauli frame on the surface code: X^mu Z^xi, mu the joint parity, xi the Xbar_src value.
5. 5 noisy rounds of the 15x15 code and an ideal readout.
A simple decoding rule that we accept: strict postselection on every source-side and cat detector of the hand-off
(any firing rejects), and a matching decoder with a complementary gap for the surface-code part. With that rule the
source code's syndrome stays equal to the pass's last noisy round in every accepted shot, so the pass decoder can use
the hand-off's syndrome in place of the ideal final round. Use the stored pass decode where the two agree and
re-decode the pass where they differ (rare). Set 1 is strict anyway. A better decoder is welcome if it stays fault
tolerant and fast, document it.

Set 1 needs per-shot pass records. The aggregate strict runs at low p used out=/dev/null. Deliver an engine command
that writes only the non-aborted shots (abort=1) and estimate its size and time for 4e6 shots at p = 1e-4 under
SI1000 and SD6. Points: set 1 at p in {1e-5, 3e-5, 1e-4, 3e-4}, sets 2a and 2b at p in {1e-4, 3e-4, 5e-4, 1e-3}
(existing chunks in s2/prod and c25/prod).

Validation: (a) the hand-off with all noise off maps the source logical state exactly onto the surface code for random
psi, including the Pauli frame, (b) single faults anywhere in the hand-off are either rejected or corrected (exhaustive
single-fault test with stim), (c) the F identity on the no-growth case.

Output per chunk: @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/<design>.<noise>.<p>.s<seed>.npz as for G3.
