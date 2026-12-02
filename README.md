# Qutrit-catalysed magic states

[![tests](https://github.com/Sohan100/qutrit-catalysed-magic-states/actions/workflows/tests.yml/badge.svg)](https://github.com/Sohan100/qutrit-catalysed-magic-states/actions/workflows/tests.yml)

We make a logical qubit magic state with a qutrit catalyst and compare it, at the circuit level, with magic state
cultivation, the protocol of Gidney, Shutty and Jones,
arXiv:2409.17595. A qutrit code holds a catalyst state that two layers of
qubit-controlled charge conjugation turn into the magic state $\ket{\omega^2}=(\ket0+\omega^2\ket1)/\sqrt2$ on a
surface code, and the catalyst comes back unchanged. The goal is to beat cultivation on output fidelity, yield and
qudit count at the same time.

Everything is simulated exactly. Our own engine follows the hybrid qubit-qutrit circuit with Pauli frames plus the
catalyst's exact encoded state, so every output fidelity comes from the state itself and not from a decoder's estimate.
Cultivation is simulated with real T gates. Both run under SD6 and SI1000 circuit noise, with the same comparison rules, listed in
[`docs/comparison-rules.md`](docs/comparison-rules.md).

![Yield per attempt against output infidelity of the four final designs and of cultivation](studies/ORCH/cc/figs/yield_vs_infidelity.png)

## Results

The final design uses a $3\times3$ qutrit surface code $[[9,1,3]]_3$ as the catalyst and a $7\times7$ rotated surface
code as the outer code, then grows the output into an $11\times11$ surface code. That is 128 qudits per pass (103
qubits, 25 qutrits) and 241 end to end, against 453 to 461 qubits for cultivation.

Yield per attempt at output infidelity $P\le10^{-5}$ / $3\times10^{-6}$ / $10^{-6}$, held-out pools of 33M to 36M
attempts per design, growth included, failures at the cut in brackets:

| noise, $p$ | ours | cultivation $d_1=3$ | ours, qudit-rounds per output | cultivation $d_1=3$ |
|---|---|---|---|---|
| SD6, $5\times10^{-4}$ | 0.7229 (332) / 0.6849 (85) / 0.6740 (29) | 0.7126 / 0.6752 / 0.6424 | 2962 / 3127 / 3177 | 7364 / 7771 / 8168 |
| SI1000, $5\times10^{-4}$ | 0.6999 (314) / 0.6953 (91) / 0.6846 (32) | 0.6971 / 0.6710 / 0.6373 | 3301 / 3323 / 3375 | 7278 / 7561 / 7961 |
| SD6, $10^{-3}$ | 0.4344 (163) / 0.3602 (41) / 0.2956 (12) | 0.395 / not reached / not reached | 4156 / 5011 / 6107 | |
| SI1000, $10^{-3}$ | 0.4286 (171) / 0.3920 (49) / 0.3441 (15) | 0.411 / 0.292 / not reached | 4674 / 5111 / 5823 | |

At cultivation's own yields our infidelity is lower in all twelve one-sided tests at $5\times10^{-4}$, each with $p\le0.0026$.
Two limits stay:

- The 90% upper limit on our own target rows is 1.4 to 1.8 times the target. Cultivation's is 1.1 to 2.0 times.
- If both sides fold their restarts into the yield, cultivation wins every row at $5\times10^{-4}$ and the $10^{-5}$
  row at $10^{-3}$.

[`notes/CC_NOTES.md`](notes/CC_NOTES.md) has the full boards, the sweep in $p$ from $10^{-7}$ to $10^{-2}$
with its figures in [`studies/ORCH/cc/figs`](studies/ORCH/cc/figs), and the fault-order runs below $10^{-4}$, and
[`notes/GOAL.md`](notes/GOAL.md) records how each design and rule was reached.

## What is where

| folder | what |
|---|---|
| [`src/protosim/`](src/protosim/) | the exact hybrid qubit-qutrit simulator: C++ engine, circuit builder, gadgets, codes, decoders |
| [`src/shared/`](src/shared/) | shared drivers: pass acceptance (`t60t.py`), growth into the surface code (`c25/growth3`), the BB hand-off, Poisson limits (`c25/dmc`) |
| [`studies/`](studies/) | one folder per study with its code, circuits, summaries and report; [`studies/README.md`](studies/README.md) lists them |
| [`notes/`](notes/) | the decision log (`GOAL.md`), the cluster log (`CC_NOTES.md`), the hand-off (`HANDOFF.md`), the BB plan and the study reports (`reports/`) |
| [`docs/`](docs/) | what is simulated, the comparison rules, how to run a campaign, where the data lives |
| [`scripts/`](scripts/) | the installer, the queue worker and the path filler |
| [`slurm/`](slurm/) | the NERSC Perlmutter worker job |
| [`tests/`](tests/) | the install check |
| [`third_party/`](third_party/) | notices for the vendored cultivation and GARI-NMS code |
| [`tools/legacy/`](tools/legacy/) | the laptop worker and the physics-lab bridge the project ran on before |

## Getting started

```bash
git clone https://github.com/Sohan100/qutrit-catalysed-magic-states.git
cd qutrit-catalysed-magic-states
bash scripts/install.sh ../run
bash ../run/tests/check_install.sh ../run
```

`install.sh` needs g++ with C++17 and Python 3.10 to 3.13. It builds a run tree with its own venv, and
`check_install.sh` rebuilds the four final circuits byte for byte and reproduces the four final boards above. Add
`--strat-smoke` to also run one fault-order chunk through the whole pipeline. On one lab-cluster core the whole check took
under a minute.

[`docs/running.md`](docs/running.md) covers queueing chunks, running workers on SLURM and building boards, and
[`docs/simulation-model.md`](docs/simulation-model.md) states exactly what is simulated and decoded.

## Citing

If you use this code or its results, please cite the repository ([`CITATION.cff`](CITATION.cff)) and, for cultivation,
C. Gidney, N. Shutty and C. Jones, "Magic state cultivation: growing T states as cheap as CNOT gates",
arXiv:2409.17595 (2024).

## License

GPL-3.0; see [`LICENSE`](LICENSE). Vendored third-party code keeps its own licence ([`third_party/NOTICE.md`](third_party/NOTICE.md)).
