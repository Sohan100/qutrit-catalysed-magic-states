## Hidden catalyst transients in dev18j, SI1000 (R7H_transients)

I couldn't write REPORT.md from this agent, so the report text is below. The full step log is in `@QCAT_ROOT@/studies/R7H_transients/NOTES.md`.

**Mechanism.** The low-est H and HX failures are one class, which we call P. A transient starts on a catalyst qutrit that sits in a single check of the detecting type, after the check before a gate. Most often the 2p resonator idle of that check's measurement tick creates it. A second fault ends it after the gate, so both in-gate check points see it. One ancilla fault hides one of the two detections: readout makes up 62% of the mask rate, reset 28% and other ancilla faults 10%. TL2 accepts the other detection as a single deviation. The three revealed segments dephase all of Zbar, so F = 1/2 whatever the outer syndrome. Three faults reach est 1.3e-9. R7F's families missed that creation tick and the non-readout masks, so its dev18j tables are about 2x low at strict cuts.

A second class, S, is a transient seen once with that one detection masked. Alone it fails only at est ≥ 1e-7. Two more faults take it to 1e-10: outer faults that complete its signature, or readout faults that put a misleading deviation in another series.

**Fix.**
- **Circuit dh.** At the second in-gate check point of each gate, the 6 X checks and the 4 Z checks that hold the weak qutrits run a second cycle on the other ancilla set. P then needs two masks. It adds no qudits (131 qubits + 43 qutrits = 174) and takes 225 ticks instead of 221. Family P falls 160x. Its failures at est ≤ 1e-9 drop from 1.4e-10 to 1.0e-12 per attempt (5e-4).
- **Decoder dec_s.** It adds every masked single crossing in the transient table as a hyper element of the Z decoder. S failures move to est ≥ 1.2e-7. Yield cost is 0.06% at est ≤ 1e-8 and 0.7% at 1e-10.
- **Rejected.** The decoder-only fix of P (dec_h) costs 13% of yield. Repeated readout cuts masks 2.6x at most, and P still needs only 3 faults.
- **Checks on dh.** The single-fault census (168,232 faults), the decoder census (148,018 accepted shots) and the pair test (20,027 accepted pairs) give 0 failures under all decoders.

**Fault distance at est ≤ 1e-8.**
- dev18jrx: 3, set by P.
- dh + dec_s: 4, set by P with two masks (est 1.4e-11, 1.0e-12 per attempt).
- S: 4 or 5 faults with the production decoder. With dec_s it does not fail below 1.2e-7, apart from one 9-fault shot at 5.1e-9.
- Two independent transients need 5 faults (9e-11). X_L needs 5.

**P(Y)** per state, central value [90% upper limit]. Natural runs are 600k attempts each on held-out seeds 79101-79213. Forced runs are 2.8M and 12.6M shots at 5e-4, and 1.8M and 4.3M at 1e-3. Each cell is Y: P [hi].

| est cut | 5e-4 dev18jrx | 5e-4 dh + dec_s | 1e-3 dev18jrx | 1e-3 dh + dec_s |
|---|---|---|---|---|
| 1e-8 | 0.373: 1.1e-9 [2.7e-9] | 0.352: 3.3e-10 [5.3e-10] | 0.090: 4.2e-9 [1.3e-7] | 0.081: 1.9e-9 [6.3e-8] |
| 3e-9 | 0.363: 7.9e-10 [2.5e-9] | 0.343: 1.5e-10 [3.5e-10] | 0.070: 2.7e-9 [1.6e-7] | 0.064: 8.8e-10 [7.8e-8] |
| 1e-9 | 0.351: 5.3e-10 [2.2e-9] | 0.332: 9.7e-11 [3.0e-10] | 0.048: 2.2e-9 [2.3e-7] | 0.044: 4.4e-10 [1.1e-7] |
| 1e-10 | 0.288: 3.4e-10 [2.4e-9] | 0.272: 4.4e-11 [3.0e-10] | | |

The 90% limits come from the zero-event limits of the broad H, HX and XA families, and at 1e-3 they are very wide. The 1e-3 dh rows use the production decoder's natural run, because dec_s on the dense 1e-3 syndromes did not finish. No S failure falls below 1.4e-7 at 1e-3 under either decoder.

**Against cultivation** (exact T, before escape).
- **5e-4:** dh + dec_s reaches 2.8e-10 at Y 0.350, against cultivation's 0.362 (97%). dev18jrx never gets below 3.4e-10. dh keeps going, to 1e-10 at Y 0.33 and 4.4e-11 at 0.27. At Y 0.362, dh gives 1.15e-9 and dev18jrx 7.6e-10. The fix costs 6% of yield, mostly from catalyst-rule rejections.
- **1e-3:** P = 3e-9 needs Y 0.089 with dh and 0.075 with dev18jrx, against 0.131. The outer decoder's own est sets that limit, so cultivation wins at 1e-3 with or without the fix.

**dev22j SD6.** dh costs 3% of yield at 5e-4 and cuts family P from 8.7e-7 to 1.6e-9 per attempt. R7F has dev22j reaching 3.6e-10 only at Y 0.244, far from uniform cultivation, so we stopped at yields.

**Files**, all in `@QCAT_ROOT@/studies/R7H_transients`:
- `code/mkpir.py` and `build_r7h.py` build dh (knobs `cat_double_ingate`, `cat_double_L [6, 15]`, 10 checks).
- `code/fams.py` (family S), `dec_s.py`, `final2.sh`, `ptable3.py`.
- Final tables are `ana/PT_*.json`.
- Laptop outputs are in `@QCAT_ROOT@/studies/R7H_transients`.

A cleanup loop of mine wrongly deleted the cloud chunks' `fails.jsonl` files after the final pooling. The tables stand, because `ana/F_*.json` keeps the pooled events. The cloud chunks just can't be re-pooled under a different class rule.