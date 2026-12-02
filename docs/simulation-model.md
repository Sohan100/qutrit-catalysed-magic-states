# What is simulated, and how

## The protocol

One catalysed pass makes one logical qubit magic state $\ket{\omega^2}_L=(\ket0_L+\omega^2\ket1_L)/\sqrt2$,
$\omega=e^{2\pi i/3}$. A qutrit catalyst, prepared in its code's $\ket{\omega}_L$, is acted on twice by the hybrid gate
$C\hat C=\ket0\bra0\otimes1+\ket1\bra1\otimes\hat C$, qubit-controlled charge conjugation, with the column of an outer
qubit code as the controls and a logical shift in between. The catalyst comes back unchanged and is checked at the end,
and the outer code then grows into an $11\times11$ rotated surface code.

The final designs use code set 3b: a $3\times3$ qutrit surface code $[[9,1,3]]_3$ as the catalyst, a $7\times7$
rotated surface code $[[49,1,7]]$ as the outer code, and three controls per layer (the column qubit and two copies,
made just before the layer and removed after it). That is 103 qubits and 25 qutrits per pass, and 241 qudits end to end
with the qutrits reused in the growth. [`../studies/README.md`](../studies/README.md) lists the other code sets and why
they were dropped.

## The engine: exact, by frames and branches

`src/protosim` is a C++ engine with a Python circuit builder. Its full specification is
[`../src/protosim/protosim_spec.md`](../src/protosim/protosim_spec.md), and the engine's own notes and tests are in
[`../src/protosim/engine/README.md`](../src/protosim/engine/README.md).

- Pauli frames carry every Clifford operation and every fault: $\mathbb Z_2$ frames for the qubits, $\mathbb Z_3$ frames
  for the qutrits.
- $C\hat C$ is not Clifford, so the engine also keeps the catalyst's encoded state exactly: for each of the $2^w$ values
  of the outer code's column bits a dictionary from syndrome class to three complex amplitudes. With $w=7$ that is 128
  branches.
  Measurements of the catalyst are sampled by the Born rule over all branches together.
- Each shot ends with the exact logical output state, two complex amplitudes, so the fidelity $F$ is exact and not a
  decoder's estimate.
- An independent dense state-vector simulator checked the engine on small instances, and all 10,999
  runs agreed. It is not used in production.

There are no density matrices and no tensor networks: noise is sampled per shot as Pauli faults, so every shot stays a
pure state. sdim is not used.

## Growth and cultivation

- Growth into $11\times11$ is Clifford, so it runs in stim's `FlipSimulator` with stabilizer randomization off, starting
  from the engine's final frame. The code is in `src/shared/c25/growth3/src`. The output fidelity combines the engine's exact output
  state with stim's logical flips and the decoder's prediction.
- Cultivation, after Gidney, Shutty and Jones, arXiv:2409.17595, is simulated with real T gates instead of the S proxy
  by the sampler in `studies/R5C_campaign/cult/cult/src`. stim samples frames on the circuit with T removed. A shot in which a fault
  flips a T gate is resimulated exactly on a stabilizer tableau with a small dense register for the magic part,
  itself checked against a dense state vector.

## Noise models

$p$ is the two-qudit gate error rate. Under SD6 every operation has error $p$. Under SI1000 one-qudit gates and idles
have $p/10$, resets $2p$, measurements $5p$, and an idle qudit in a tick that holds a measurement or reset anywhere
pays an extra $2p$. That is GSJ's global resonator rule, one of the [comparison rules](comparison-rules.md). $C\hat C$ is native
in both models.

## Decoders and post-selection

| stage | decoder | where it runs | post-selection |
|---|---|---|---|
| catalyst preparation | lookup tables: the gauge fix, then PC | engine, real time | SD6: PIG0 discards a Z-change row unless every later catalyst detector is silent |
| $C\hat C$ layers | `LUT2` corrections when both Z checks of a column fire | engine, real time | none |
| copy flags | none | engine | SF0 keeps a flagged row only if every catalyst detector is silent |
| outer code | `LiftGap2`, an exact minimum-weight complementary gap on a lifted graph of the stim error model | Python with numba | soft cut on $0.75\,p_{wX}+p_{wZ}$, the decoder's probability of being wrong |
| catalyst final check | $\lambda=x_L\cdot m \bmod 3$, zero syndrome, TL2, and the C recovery stage | Python | hard: $\lambda=1$ |
| growth | pymatching complementary gap on the joint pass-plus-growth model, a split decoder for X | Python | soft cut on $-\min(g_X,g_{ZM})$ dB, capped at 53 dB for SF0 rows |

A board ranks the kept attempts by the last key and reports the yield per attempt at the largest cut whose mean
infidelity meets the target. Cultivation uses GSJ's own decoder: hard post-selection on its post-selected detectors and
a pymatching complementary-gap cut.
