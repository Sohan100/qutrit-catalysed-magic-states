## Design

### Outer code, logical and schedule

The outer code is $[[72,12,6]]$ of `studies/BB/baseline/bbcodes.py`. The magic state goes into logical 0 of the
symplectic basis in `logicals_72.json`,
$$\bar Z=Z_7Z_8Z_9Z_{10}Z_{27}Z_{29},\qquad \bar X=X_8X_{22}X_{30}X_{46}X_{54}X_{68}.$$
Both have weight 6, and the six column qubits carry the $w=6$ branch bits. The other eleven logical qubits stay in
$|+\rangle$ and are never controlled. Nine X checks meet the column, each in two column qubits. We run the layers in
the order $7,8,27,9,10,29$, which leaves 3 of these 9 checks straddling the first three columns instead of 5, so the
outer round in the middle of each gate measures 33 of the 36 X checks.

Every outer round uses the depth-7 CNOT schedule of Bravyi et al., Table 5, as `studies/BB/baseline/bbcircuit.py` writes
it. A full round takes 8 ticks. The X ancillas reset in the tick of CNOT layer 0, the Z ancillas measure in the tick of
CNOT layer 6, and the Z ancillas of the next round reset in the tick that measures the X ancillas. `code/outer72.py`
extends a copy of `gadgets/outer.py` with this layout and with `bb72_code()`, and `code/build72.py` extends a copy of
`protocols/build.py` with the outer spec `bb72:<j>`. No shared protosim file was changed.

### Catalyst

The catalyst is the qutrit code $[[19,1,6]]_3$ with Steane error correction from four-encoder verified factories, the
catalyst of set 2a, in detect mode. We picked it over the $5\times3$ surface code because the $Z$ distance of the
catalyst matters too. A $\hat Z_L$ made before gate 1 plus one control flip between the gates leaves $\lambda=1$ and
turns the output into $\bar X|\omega^2\rangle$, so this class needs $d_Z^{\rm cat}+1$ faults, 4 for the $5\times3$
code and 7 for $[[19,1,6]]_3$. The class of bracketed control flips below caps the pass at 4 anyway, so in hindsight the
$5\times3$ code would reach the same fault distance with fewer qutrits. We did not test it.

The catalyst is checked by one merged Steane round after every layer. The qudit-level rule of `post/softcat_q.py`
decides acceptance: a qutrit flagged in one slot is tolerated as a readout error, a qutrit flagged in two slots
rejects the attempt, and $\lambda$ is read after the rule's weight-1 correction of the final string. A soft preparation
round precedes gate 1 and one Z-check cycle precedes the final readout.

### Copies and the outer cadence

Copies follow the current surface design. Under SD6 each layer has seven controls, the column qubit and six fresh
copies, each driving 3 catalyst qutrits, so a layer takes three ticks. The copies are measured right after the unfan
and their flags are post-selected, as in s8f. Under SI1000 each layer has three controls driving groups of 7, 6 and 6
qutrits. Each layer gets its own pool of two copies, reset as late as possible and measured in the next tick that
already measures qubits, as s10q shares measurement ticks. Seven controls cost more under SI1000 because every flag
measurement adds resonator idling, and the screening below confirms it.

The outer code gets two full preparation rounds, a round after the third layer of each gate that also measures the
non-straddling X checks, a full round between the gates and the noiseless final round. No outer detector is
post-selected. SI1000 uses the global resonator rule of the final boards.

Sizes of the main circuit, as follows:

| | SD6 | SI1000 |
|---|---|---|
| ticks, compiled | 137 | 284 |
| noise locations, factories included | 35,000 | 75,343 |
| peak qubits and qutrits in the main circuit | 145 and 57 | 153 and 57 |
| qutrits of the two offline factories | 152 | 152 |
| mirror DEM detectors, X-type and Z-type | 463, 210 and 253 | 415, 210 and 205 |
| mirror DEM mechanisms | 14,323 | 14,131 |

`code/mkpir.py` holds the knobs and builds `pir/p72_<noise>_<p>.pir`. The engine is `studies/R12R_rtcorr/engine/protosim_r12`.
