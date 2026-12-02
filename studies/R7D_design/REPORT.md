I didn't get there under both noise models. One design now beats colour-code cultivation ($d_1=3$) on fidelity, yield and end-to-end qudit count under SI1000. Under SD6 we win only at targets below cultivation's floor ($P\le2\times10^{-6}$). At $P\le10^{-5}$ cultivation keeps 0.396 of attempts and we keep 0.295, and no design we tried closed that gap. Writing REPORT.md was refused, so the full report is below. Failures are counted as $1-F>10^{-6}$ from the exact engine record. Every design decision comes from held-out seeds 78001-78999.

**Best designs.** For SI1000 it is dev17l with three changes:
- The reused copies are reset just before their first use (L6).
- A failed catalyst preparation is redone while the outer code runs two more rounds (restart, R).
- The pass grows into an $11\times11$ code instead of $15\times15$.

For SD6 it is dev22q with the same restart and the same growth.

**Scoreboard.** The first three columns are yield at $P\le10^{-5}$, $3\times10^{-6}$ and $10^{-6}$, with failure counts in brackets. Then qudit-rounds per output at $10^{-6}$, and qudits for the pass alone and end to end (qutrits reused as growth qubits, or kept separate).

| | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out | qudits |
|---|---|---|---|---|---|
| SI1000, ours | 0.442 (29) | 0.375 (7) | 0.312 (2) | 7.7k | 128, 241 or 266 |
| SI1000, cultivation $d_1=3$ | 0.411 (42) | 0.283 (10) | 0.043 (0) | 88.7k | 15, 454 |
| SI1000, cultivation $d_1=5$ | 0.033 | 0.032 | 0.026 | 26.2k | 42, 463 |
| SD6, ours | 0.295 (27) | 0.229 (6) | 0.202 (1) | 9.2k | 128, 241 or 266 |
| SD6, cultivation $d_1=3$ | 0.396 (34) | 0.023 | 0.023 | 172k | 15, 454 |
| SD6, cultivation $d_1=5$ | 0.050 | 0.050 | 0.045 | 20.0k | 42, 463 |

- **SI1000 at equal yield.** At $Y=0.30$ our $P$ is $4.5\times10^{-7}$ and cultivation's is $3.3\times10^{-6}$. With 2 failures, the 90% upper limit at our $10^{-6}$ point is about $3\times10^{-6}$.
- **SD6, why the 0.023 entries hide a near miss.** Cultivation $d_1=3$ reaches $3.0\times10^{-6}$ at $Y=0.30$ and goes no lower. At that yield we are at $1.1\times10^{-5}$, so it wins there. At $Y=0.20$ we are at $5\times10^{-7}$ and it is at $3.8\times10^{-6}$.
- **Before growth** cultivation is much smaller: 15 or 42 qubits, against our 128.

**Ledger.**
- **Pass size (qubits + qutrits, live peak in brackets):**
  - dev17l and dev22q: 103 + 25 = 128 (dev22q 117)
  - dev18j and dev22j: 174 (dev22j 158)
  - s3a and s3as: 230 (164, 161)
  - s2k: 139
  - s2qj: 267 (153)
  - O5: 80
  - K5: 120
- **Growth** takes $2D^2-1$ qubits once the catalyst is measured: 449 at $D=15$ and 241 at $D=11$. Separate qutrit hardware adds 25, 43 or 99. The set-2 hand-off needs 561 with reuse, 604 to 732 without.
- **At matched $d=11$ output** we need 241 to 266. GSJ needs 454 (its $d=15$ grafted code idles like $d=11$). Hirano needs 241 and RP2 MSC-5 needs 251, both from papers that simulate with S-gate stand-ins for T. At $d=7$, RP2 MSC-3 needs 103 against our 128.

**Loss budget (8.05M attempts each).**
- **dev17l, SI1000:**
  - Losses: catalyst preparation 19%, copy flags 20%, $\lambda$ 10%, final syndrome 12%, TL2 4%.
  - Kept: 35%, plus 3.6% recovered by C.
  - Causes: catalyst-ancilla readout drives the preparation aborts, copy idle and copy gates drive the flags, catalyst data idle and check gates drive the catalyst rule.
  - The cut to $10^{-6}$ costs 14% of what is kept, and growth costs 27% more.
- **dev22q, SD6:**
  - Losses: preparation 11%, flags 15%, $\lambda$ 17%, final syndrome 19%, TL2 7%.
  - Kept: 31%, plus 3.9% recovered by C.
  - Causes: catalyst data idle at the full SD6 rate carries 0.49 of the 0.71 first-order catalyst rejections.
  - The cut costs 44% and growth 9%.

**Candidates.** Every census below is clean.
1. **seq:2 control.** The builder cannot make it.
2. **npool 1 and 2.** These add 26% and 8% qutrit-ticks. Rejected.
3. **K5 (one catalyst ancilla set).** Ymax drops 9% under SI1000 and 3% under SD6, and SD6 failures rise ($p=0.04$). Rejected.
4. **P (catalyst preparation used as information only).** Ymax rises 11% under SI1000 and 4% under SD6, with no failure excess.
5. **R (restart).**
   - Free under SD6: conditional Ymax 0.3935 against 0.3939 over 0.8M attempts.
   - Not free under SI1000 with dev17l's copies: 4% less conditional yield and ten times the failures ($p<0.01$), because the copies idle through the wait.
6. **L6 (late copy reset).** It removes that SI1000 cost: conditional Ymax 0.4874 against 0.4872 over 1.2M attempts, no excess. Adopted together with R.
7. **$11\times11$ growth.** Same failure rate as $15\times15$ on the same pass shots (3.05M SI1000, 2.85M SD6), with 17-24% less volume. At $Y\le0.25$ it had 7 failures against 4, which is not significant. Adopted.
8. **O5 ($5\times5$ outer code, 80 qudits).**
   - Ymax rises 23% but failures per yield double (over 4.4M: 0.351, 0.288, 0.172).
   - Under SD6 it is worse at every yield ($p=0.019$).
   - It stays only as a smaller-footprint option. O5L6, O5PL and O5W2L6 passed their censuses but were stopped.
9. **O75 ($7\times5$).** Only a pass-level estimate, not pursued. Reusing the catalyst across outputs was not simulated.

**Verdict.**
- **SI1000:** the design beats $d_1=3$ on all three criteria end to end, and beats $d_1=5$ by 12 to 13 times in yield.
- **SD6:** we beat $d_1=3$ by 9 times at $10^{-6}$ and win on volume. We lose yield at $10^{-5}$, and near $3\times10^{-6}$.
- **Why the loop stopped:** two design rounds moved SD6 only by the restart's 12%. Since the SD6 loss is storing the catalyst at the full idle rate, closing it would need a smaller distance-3 catalyst or a shorter pass.

Two W2L6 chunks are still running on the laptop and aren't needed. Unqueued jobs are parked in hold2, hold3, hold5 and hold6.

Files are in @QCAT_ROOT@/studies/R7D_design (cloud) and @QCAT_ROOT@/studies/R7D_design (laptop):
- NOTES.md
- out/plmix.json
- out/rmix17.json
- out/rmix22.json
- out/rst_g11_17.json
- out/rst_g11_22.json
- out/pool_*.json

----
R7D_design:
NOTES.md
REPORT.md
cen
code
data
jobs1
jobs10
jobs11
jobs12
jobs2
jobs3
jobs4
jobs5
jobs6
jobs7
jobs8
jobs9
pir
quick
smoke
xfer

R7H_transients:
NOTES.md
ana
bundle
census
code
cout
fam
nat
pairs
pir
probe
redec
tabcache
twin

 dev18jdhrx at 1e-3: faults_bad 0 of 168,232 single faults over 27,411 locations
  (first census attempt; the decoder-level census is running, code/census3.sh).

## 13:50 PDT. Circuit checks for dh (dev18jdhrx, SI1000 1e-3)
- Pair test (code/pairs.py, noiseless twin, 60,000 configurations of two faults, at least one on a qutrit-side
  location, rate-weighted): 45,246 completed, 20,027 accepted, 0 failures under the production decoder and under
  dec_h.
- Engine single-fault census: 0 bad of 168,232 single faults over all 27,411 locations. The decoder-level census
  (catfilter + dec_is + dec_h on every accepted single-fault shot with an outer detector) is running
  (code/census5.sh). The engine's single-mode dump lines lack the closing brace of the outer object, which broke
  the first two attempts; code/catfilter_r7h.py appends it.
- Footprint: dh keeps 131 qubits + 43 qutrits at peak (the second cycle uses the other ancilla set), 225 ticks
  instead of 221 under SI1000 (125 instead of 123 under SD6), qudit-ticks +1.2% (qubits) and +0.9% (qutrits).

## 14:10 PDT. 5e-4 tables, production decoder (natural: laptop held-out chunks 79101-79103 and 79201-79203, 600k
## attempts each; forced: b5+b5P 1.8M, h5+h5P+hH5 2.2M; code/ptable2.py, ana/pt_b5_o.json, ana/pt_h5_o.json)
| est cut | dev18jrx Y | P central [90% hi] | dh Y | P central [90% hi] |
|---|---|---|---|---|
| 1e-7 | 0.389 | 2.9e-9 [4.2e-9] | 0.365 | 1.6e-9 [2.6e-9] |
| 1e-8 | 0.373 | 9.9e-10 [2.6e-9] | 0.352 | 2.7e-10 [1.3e-9] |
| 3e-9 | 0.363 | 7.2e-10 [2.3e-9] | 0.343 | 1.3e-10 [1.2e-9] |
| 1e-9 | 0.351 | 4.9e-10 [2.1e-9] | 0.332 | 8.1e-11 [1.2e-9] |
| 3e-10 | 0.322 | 3.7e-10 [2.1e-9] | 0.306 | 4.3e-11 [1.3e-9] |
| 1e-10 | 0.288 | 3.2e-10 [2.3e-9] | 0.273 | 2.6e-11 [1.4e-9] |
- Direct counts: baseline 20 failures in 600k attempts, the lowest at est 4.2e-3; dh 10 failures, none at est <= 1e-2.
- The 90% limits come almost entirely from the zero-count limits of H and HX (proposal weight 1e-4 per event with
  1.4M to 1.8M shots), so they say little. Group choice per lowp.py rule: dh's H class takes the H-heavy group (no
  event at est <= 1e-7); the P-heavy group, outside the factor-2 window, holds one H event at est 7.6e-10.
- Against cultivation d1 = 5 (2.8e-10 at Y 0.362): the corrected baseline never reaches 3e-10 (P-class floor near
  3e-10 per state); dh reaches 2.7e-10 at Y 0.352 (97% of cultivation's yield) and goes on to 8e-11 at Y 0.332 and
  2.6e-11 at Y 0.273, below any exact-T d1 = 5 point.
Shell cwd was reset to /home/claude