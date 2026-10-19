# R8G_growth: exact low-P growth estimator, end to end against exact-T cultivation d1 = 5

The REPORT.md write was refused, so this message is the report. Our main result: at 5e-4 SI1000 the dh design beats cultivation at matched P on yield, volume and, at D = 11, qudit count. The validation shows that the decoder's own estimate is too low at harder key cuts. If that gap reaches 100x at the scoreboard cuts, the 5e-4 SI1000 win is lost.

**Method**
- We write P per output state as a sum over fault classes.
  - Each class is forced with exact weights w = 1 / sum_k beta_k N_k(x) / R_k and decoded by the production decoders.
  - F comes from the engine record, and a failure is 1 - F &gt; 1e-6.
- The pass classes are R7F/R7H's. We add three chain families built from exact single-fault effects:
  - **Q:** minimal outer-code X logicals in the pass.
  - **G:** minimal X logicals of the growth.
  - **J:** minimal logicals of the joint split graph that use both pass and growth edges. Its pass part is forced in the engine and its growth part is injected into the growth.
- Shots with no core get the decoder's own estimate, which we call the rest.
- Seeds are 89001-89999. Some growth-core runs use six-digit seeds starting 89 instead.
- Each point has 0.2-1.2M forced pass shots, 80-300k natural attempts, 7-123k G shots and 10-40k J shots.

**Validation**
- **Class G:** forced counts match natural counts bin by bin in gX.
  - 2e-3, clean pass: 37 natural against 30.7 forced.
  - 2e-3, real pass rows: 25 against 26.8.
  - 1e-3, real pass rows: 9 against 12.9.
- **Families J and Q:** their cores regenerate exactly, and engine replays match on Windows and Linux.
- **Direct counts over the estimate, growth key alone** (dmc_lib 90%):

| Noise point | key &gt;= 20 dB | key &gt;= 30 dB | key &gt;= 40 dB |
|---|---|---|---|
| SI1000 1e-3 | 1.8 [0.9, 3.3] | 4.1 [1.5, 9.2] | |
| SI1000 2e-3 | 2.6 [1.0, 5.8] | | |
| SD6 1e-3 | 2.9 [1.4, 5.5] | | |
| SI1000 5e-4 | | | 15 [4, 40] |

- So the estimate is 2-3x low at key &gt;= 20 (P 1e-4 to 1e-3) and 4-15x low at key &gt;= 30-40 (P near 1e-5).
- **Tail failures:** in 8 of the 9, the pass decoder was unsure (est 1e-5 to 0.4) and the joint decoder then committed wrongly at 32-52 dB.
  - We re-decoded the two 5e-4 cases with a wider hand-over enumeration and with the soft X output. Neither moved the gap by more than 4 dB.
  - So the decoder model itself is overconfident on these many-fault shots.
- **With a pass est cut at 1e-9:** no natural failure is left. At SI1000 5e-4, key &gt;= 20, we see 0 against 0.32 expected, so any excess is under 6x.

**Cheapest fix**
Growth does limit P: at key 100, family J is 79% of dh's P and 54% of dev22j's. Key cuts cannot remove J, because the joint X gap stops growing at 113.9 dB. An extra X margin gives the same frontier.

The fix is to cut on the pass decoder's est as well as the growth key. It needs no qudits and no extra time, and removes 85-100% of J with no yield loss.
- dh at key 100 goes from 1.5e-10 to 4.6e-11 at Y 0.28.
- The same cut also removes the tail failures that no family covers.
- dev18j stays limited by the pass's class P.
- dev22j stays limited by class Q, which is 38x its SI1000 rate.

**Scoreboard**
Each cell is our yield at cultivation's pre-escape P (2.8e-10 at 5e-4, 3.3e-9 at 1e-3), shown as central [rest x20], followed by volume per output in qudit-rounds. The pre-escape P only bounds cultivation's end-to-end P from below, so its true yield at matched P is at most the value shown.

| Point | Ours, D = 11 | Ours, D = 15 | Cultivation d1 = 5 |
|---|---|---|---|
| dh SI1000 5e-4 | 0.323 [0.289], 7.8k | 0.320 [0.284], 9.2k | &lt;= 0.187, 11.8k |
| dev18j SI1000 5e-4 | 0.258 [0.244], 9.8k | 0.254 [0.238], 11.7k | &lt;= 0.187, 11.8k |
| dev22j SD6 5e-4 | 0.238 [0.182], 8.7k | 0.238 [0.180], 10.4k | &lt;= 0.227, 11.5k |
| dev18j SI1000 1e-3 | 0.058 [0.040], 31.9k | 0.040 [0.033], 51.0k | &lt;= 0.035, 19.6k |
| dev22j SD6 1e-3 | 0.039 [0.013], 37.9k | 0.039 [0.013], 41.9k | &lt;= 0.052, 17.2k |

Qudits end to end: we need 241 at D = 11 or 449 at D = 15, which becomes 284 and 492 if the 43 qutrits are counted as separate devices. Cultivation needs 463.

**Reading**
- **SI1000 5e-4:** dh beats cultivation at matched P.
  - Its yield is 0.32 against at most 0.19.
  - Its volume is 7.8k-9.2k against 11.8k.
  - At D = 11 it uses about half the qudits.
  - This holds with the rest x20. With the rest x100 it fails, because P cannot go below 3.7e-10.
- **SD6 5e-4:** dev22j is level with cultivation at the central value and loses with the rest x20.
- **1e-3:** cultivation wins on volume at every point, and on yield under SD6.

**Limits**
- No row reaches cultivation's P at the 90% upper limit, which sits near 5e-9 per state. It is set by the H, HX and S classes, which have no events in our forced pools. R7H's 12.6M-shot pass-only pool reaches 3.0e-10.
- The (est, key) cut is chosen on the same held-out rows it is scored on.
- dev18j has no forced S class.
- G and J double count shots that also hold a pass core, which errs on the side of a higher P.

Everything is in /tmp/claude-0/decstudy/R8G_growth:
- NOTES.md
- code/
- ana/score.txt
- ana/valid.txt
- ana/val2.txt