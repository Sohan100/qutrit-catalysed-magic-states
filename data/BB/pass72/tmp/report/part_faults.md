## Single faults

`code/single72.py` runs the engine's `single` mode on every location of a PIR, the offline factories included, times
every Pauli of its channel, one fault per shot. Shots with no detection event at all are the engine's strict
acceptances, and the engine reports none with $F<1-10^{-9}$. Every other shot goes through the catalyst rule and, if
accepted, through joint GARI-NMS-8. A fault fails if its shot is accepted with $1-F>10^{-6}$. `single_fault.csv` holds
the counts, as follows:

{{SINGLE_TABLE}}

No single fault fails at the loosest cut, so none fails at any cut. The two PIRs of one noise model differ only in their
rates, so their counts agree.

## Pairs of faults

`code/pairs72.py` checks pairs on the zero-rate twin of each $10^{-3}$ PIR, two shots per pair. The window test puts
$E\in\{X,Z,XZ\}$ on every catalyst data qutrit before its CC of the first layer of every window of consecutive layers
in both gates and $E^{-1}$ after its CC of the last layer, the half-cancelled class, 2,394 pairs. The random test draws
20,000 uniform pairs of faults on column qubits, copies and catalyst data qutrits. Results, as follows:

{{PAIR_TABLE}}

Every failing random pair is a pair of single-gate flips whose bracketing partners explain the same syndrome with the
other value of observable 0, the class of bracketed flips. Their forced gaps lie between $-28.7$ and $+1.4$ dB
(`out/pairs/*.failgaps.json`), so every cut above 2 dB removes them.
