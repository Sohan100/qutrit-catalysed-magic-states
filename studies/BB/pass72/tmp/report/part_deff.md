## Fault distance

The plan's formula $d_{\rm eff}=\min(d_X^{\rm cat},d_{\rm out})$ gives 6 here. Two fault classes that it does not
count bring the pass down, and we found both with forced faults on the zero-rate twin of the SD6 $10^{-3}$ PIR
(`code/force72.py`). The terms, as follows:

| class | faults | evidence |
|---|---|---|
| $\hat X_L$ on the catalyst between the gates | $d_X^{\rm cat}=6$ | code distance |
| outer logical | $d_{\rm out}=6$ | code distance, and a weight-6 circuit logical in the depth-7 memory of `studies/BB/baseline` |
| $\hat Z_L$ before gate 1 plus one single-gate control flip | $d_Z^{\rm cat}+1=7$ | argument above |
| half-cancelled catalyst error | 6 with a check after every layer, 2 with one check point per gate | `logs/exp_halfcancel_old_and_final.log`, window test of `code/pairs72.py` |
| bracketed control flips | 4 | `logs/exp_bracket.SD6.0.001.log`, random pairs of `code/pairs72.py` |

So $d_{\rm eff}=4$.

Half-cancelled catalyst errors. A catalyst Pauli $E$ present while a layer acts becomes $E^{-1}$ in the branches where
that layer's control is 1, so after several layers it is $E^{\pm1}$ with the parity of their controls. A second fault
$E^{-1}$ after them cancels it in one parity class only. The catalyst rule rejects the other class, so the accepted
state is projected on that parity. Over all six layers of a gate the parity is $\bar Z$, the projection measures the
logical qubit and $F=1/2$. With one doubled check point per gate this takes two faults: 23 of 40 forced shots with
$X$ before gate 2 and $X^{-1}$ after it were accepted, all with $F=1/2$, and windows of four and five layers gave $Z$ on
four or five column qubits, which the decoder completes to $\bar Z$. With a check after every layer, an error that
lives through $k$ layers is flagged in $k-1$ rounds. The rule tolerates one flag, so a window of $k\ge3$ layers needs
$k-2$ more faults to hide its flags and leaves $Z$ on at most $k$ column qubits, and the cheapest way to $\bar Z$ again
needs six faults. In the forced test every window of three to six layers was rejected in all 40 shots.

Bracketed control flips. An $X$ on column qubit $r$ just before the fan-out of its layer and another just after the
unfan flip the controls of that layer only. Between two outer rounds the data error cancels, so the outer checks see
nothing. One such pair is a single-gate flip, which $\lambda$ rejects. A pair around the layer of each gate flips the
controls of both gates, $\lambda$ stays 1 and the output is $\bar X|\omega^2\rangle$, as follows:

| forced faults on column qubit 8, SD6 $10^{-3}$ | accepted of 30 | detection events | wrong |
|---|---|---|---|
| $X$ before and after its gate-1 layer | 0, all $\lambda\ne1$ | | |
| $X$ before and after its gate-2 layer | 0, all $\lambda\ne1$ | | |
| $X$ after its gate-1 layer and before its gate-2 layer | 30 | 6 | 30 |
| $X$ before gate 1 and after gate 2 | 30 | 6 | 0 |
| all four | 30 | 0 | 30 |
| the first three | 30 | 3 | 30 |

The four faults are an undetectable logical, so two of them give a decoder tie and three a confident wrong answer.
The same holds with the two pairs on different columns. No catalyst can see this class, because the controls are
consistent in each gate, and no outer round can, because the column is busy during its own layer. Closing it would
need checks that read the column through its copies during the layer. The surface design has the same class, where
its $d_X^{\rm cat}=3$ hides it.

### How we got to this cadence

The catalyst cadence changed twice, as follows:

1. One doubled check point per gate with all six layers pipelined gave the best catalyst yield, 0.53 at SD6
   $5\times10^{-4}$ and 0.28 at $10^{-3}$. Without a catalyst cycle before the final readout it failed the single-fault
   test on 1,728 faults: an $X$ on the catalyst after the Z extraction of the gate-1 check point lives through gate 2,
   measures $\bar Z$ and is flagged only once. The Z-check cycle before the final readout removed them.
2. With that cycle the single-fault test passed, but 8 of the 5,722 decoded shots of a calibration chunk at SD6
   $10^{-3}$ had $F=1/2$, a rate of $1.4\times10^{-3}$ that no decoder can fix. The forced test of the half-cancelled
   class showed the cause.
3. A check after every layer makes that class need six faults. We found the bracketed flips only after production had
   started, so we kept this cadence. A doubled check after every second layer would give five for the half-cancelled
   class, enough for $d_{\rm eff}=4$, and kept 0.25 and 0.063 of the attempts in screening against 0.18 and 0.032 for
   the cadence we ran.
