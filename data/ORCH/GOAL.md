# GOAL (reconstructed on Oct 17 from the session transcript after the cloud workspace was reset)

The first part of the original GOAL.md (created 02:20 PDT Oct 12) is lost. Its last lines, as read at 09:40 PDT Oct 12:

oot 12645 Oct 11 08:25 ROUND5.md
-rw-r--r--  1 root root  6163 Oct 12 02:02 ROUND6.md
-rw-r--r--  1 root root 90835 Oct 10 07:48 VERIFIED.md
-rw-r--r--  1 root root 72778 Oct 10 07:18 VERIFIED_r3.md

plus a qubit fault) down to 1.7e-10, X_L needs 5. dev22j 3
  down to 9.7e-9, 4 down to 1.3e-9. dev17l 3 everywhere (3 X faults on one catalyst row invisible, floor 2e-10 at the
  clean syndrome). dev22q 3 everywhere (X_L floor 1.9e-9). Exact-T cultivation: 2 at d1=3, 3 at d1=5.
- Pass alone, P at yield Y: dev18j 1e-3 Y .136 6.6e-8, .116 9.6e-9, .090 1.9e-9, .047 4.2e-10. dev18j 5e-4 .403 1.6e-8,
  .387 2.2e-9, .372 5.8e-10, .350 2.8e-10. dev22j 5e-4 .338 2.4e-8, .320 3.9e-9, .298 1.1e-9, .244 3.6e-10. dev17l 1e-3
  .240 1.8e-7, .177 5.0e-8, floor 2e-8. dev17l 5e-4 .571 4.9e-8, .481 4.9e-9, .357 1.9e-9. dev22q 1e-3 floor 5e-7.
- Versus exact-T cultivation before escape: at its own points cultivation wins (1e-3: P 3e-9 needs Y 0.09-0.10 from
  dev18j against 0.131 SI1000. 5e-4: P 2.8e-10 needs Y 0.35 from dev18j against 0.362). Between d1=3 and d1=5, our
  SI1000 designs give more yield: dev17l 1.35x-1.8x at 1e-3 for P 1e-7 to 8e-7, dev18j +3% to +13% at 5e-4 for 1e-9 to
  1e-7. SD6 designs at most tie. Growth: direct counts only (the growth decoder re-decodes the catalyst).
- Lever for R7D: removing the H and H2 families (readout flips hiding catalyst transients) would lift dev18j toward
  fault distance 5 (X_L), above cultivation's 3, which should win at and below 5e-4 and maybe at 1e-3.

## R7D_design result (about 09:40 PDT Oct 12). Report: R7D_design/REPORT.md (saved from its final message)
- Best SI1000 design: dev17l + L6 (reset the reused copies just before first use) + R (a failed catalyst preparation is
  redone while the outer code runs two more rounds) + growth into 11x11 instead of 15x15. Best SD6 design: dev22q + R +
  11x11 growth. GSJ's d = 15 grafted code idles like a d = 11 surface code (GSJ Fig. 16), so 11x11 matches its protection.
- Scoreboard at p = 1e-3, yield at P <= 1e-5 / 3e-6 / 1e-6 (k), qudit-rounds per output at 1e-6, qudits pass / end:
  SI1000 ours 0.442 (29) / 0.375 (7) / 0.312 (2), 7.7k, 128 / 241 (qutrits reused) or 266.
  SI1000 cultivation d1=3 0.411 / 0.283 / 0.043, 88.7k, 15 / 454. d1=5 0.033 / 0.032 / 0.026, 26.2k, 42 / 463.
  SD6 ours 0.295 (27) / 0.229 (6) / 0.202 (1), 9.2k. SD6 cultivation d1=3 0.396 / 3.0e-6 at Y 0.30 and no lower /
  0.023, 172k. d1=5 0.050 / 0.050 / 0.045, 20.0k. At Y = 0.30 under SI1000 our P is 4.5e-7 against 3.3e-6.
- Verdict: under SI1000 the design beats colour-code cultivation d1=3 on all three criteria end to end, and d1=5 by
  12-13x in yield in this P range (d1=5 still reaches far lower P). Under SD6 we win only below about 2e-6 and lose at
  1e-5 and 3e-6. The SD6 loss is the catalyst data idling at the full SD6 rate (0.49 of 0.71 first-order catalyst
  rejections), so a shorter pass or a smaller distance-3 catalyst is the lever. At d = 11 output Hirano (241) and RP2
  MSC-5 (251) tie our footprint. Before growth cultivation is far smaller (15 or 42 against 128).
- Rejected or parked: npool 1/2, K5, O5 (5x5 outer, kept only as a small-footprint option), seq:2, O75 not pursued.


## Round 8 launched (09:50 PDT Oct 12)
- Sohan got the R7D scoreboard (SI1000 win against d1 = 3 at 1e-3, SD6 gap, footprint caveats).
- R8S_sd6 (workflow w9bqy7wjw, seeds 88001-88999, at most 8 laptop jobs): close the SD6 gap on dev22q by cutting catalyst
  idle (later preparation, earlier measurement, schedule compression), keeping catalyst events dated after the last gate,
  a shorter pass, then a smaller distance-3 catalyst. Port gains to dev17l + L6 + R.
- R8G_growth (workflow wt3wa713t, seeds 89001-89999, at most 5 laptop jobs): exact low-P estimator for the growth stage
  composed with R7F's pass method, then dev18j, dev22j and R7H's dh end to end at 5e-4 and 1e-3 against cultivation d1 = 5
  (pre-escape P taken as a lower bound on its end-to-end P).
- R7H_transients (w8qjaw40o) still running. Seeds 90001-91999 kept free for a later confirmation round (R8C: more
  statistics on the SI1000 1e-6 point, 5e-4 and 2e-3 versions of the best compact designs).
- Laptop at 09:45: 15 running (11 R7H, 2 R7D W2L6 not needed, 2 CMP), queue 51 CMP + 234 CULT.


## 10:30 PDT Oct 12 check-in
- Laptop alive (logs 10:28 PDT). Running 6 R7H, 4 R8S, 5 CMP. Queue 10 R7H, 4 R8S, 44 CMP (3e-4, 1e-4), 234 CULT.
  New failures: R7H b5/dh5 s79101-03/s79201-02 (08:56 PDT, R7H re-ran them as _dec jobs), R8G xdiag0/1 (10:16 PDT,
  R8G's own diagnostics). No campaign failures. Our sets are not done, so no harvest yet.
- R8S (pass-level quick screens, SD6 1e-3, 100k each, est-cut proxy, not decisions): dev22qrx Ymax 0.350, Y(est<=1e-5)
  0.205, Y(est<=1e-6) 0.128. s8g (cycles aligned with the outer rounds, early rounds and fan-outs, shift in the
  measurement tick, copies measured in X after their last CC with no copy flags, no end cycle) 0.490 / 0.3945 / 0.313.
  Catalyst idle 636 -> 345 locations, 115 -> 84 ticks. Censuses clean (pass and growth arms), pair tests running.
  Idea 2 (late catalyst events) worth at most 0.7%, dropped. Held-out g11 chunks s8d, s8e, s8g running on the laptop.
- R7H: R7F's dev18j strict-cut P at 1e-3 was low by 3-9x (pure hidden-transient class, creation in the resonator idle
  R7F's neighbourhoods missed). Deep floor near 4e-9 per state at 1e-3, so cultivation d1 = 5 (3e-9 at Y 0.131 before
  escape) wins at 1e-3 on fidelity. At 5e-4 dh (doubled in-gate check points) reaches 2.7e-10 at Y 0.352 and 8e-11 at
  0.332, fault distance 4 at strict cuts (X_L 5). dec_s (masked single crossings as hyper elements) is nearly free.
- No message to Sohan: the SD6 gain is a proxy screen until the g11 chunks report.


## 12:20 PDT Oct 12 check-in
- Laptop alive (logs 12:15 PDT). Running R7H 12, R8G 2, R8S 1. Queue R7H 3, R8G 1, R8S 8, CMP 44, CULT 234. No new
  failures since R8G xdiag0/1 (10:16). Cloud disk was full (306 MB free): B_handoff2/tables (96 old decoder .npy
  tables, 2.7 GB) gzipped in place (README_gz.txt), now 2.7 GB free.
- R8S: the MX strip (copies read in X after their last CC, no copy flags) has a confident 2-fault class (copy reset
  X error plus one catalyst fault, fails at est 3e-8 in about 1% of outcome draws), so s8e, s8g, s8h, s8i are
  rejected. Final candidates: s8f (SD6: aligned cycles, early rounds and fan-outs, shift in the measurement tick,
  flagged copies, no end cycle, catalyst-rule rejections 0.710 -> 0.504) and s7f (SI1000 port, dev17l + L6 + the same
  knobs). Both pass zero mode, census, random and targeted pair tests. Held-out: s8d (s8f + end cycle) 400k, no
  failure up to Y 0.448 with restart. s7f 200k (cloud) no failure up to Y 0.464. s8f chunks just started. Not yet a
  confirmed scoreboard change, so no message.
- R7H (5e-4 SI1000, pass alone): dh + dec_s 3.1e-10 [6.9e-10] at Y 0.352, 1.1e-10 [5.1e-10] at 0.332. Cultivation d1 = 5
  pre-escape 2.8e-10 at 0.362, so dh + dec_s reaches it at 0.351 (97%). At 1e-3, P = 3e-9 needs Y 0.089 (dh) against
  0.131.
- R8G: the growth X sector is overconfident (class G, 4-of-7 and 5-of-7 chain cores across the 9x7 patch during the
  hand-over), validated at 2e-3 against direct counts. First end-to-end table, dev18j SI1000 5e-4, D = 15: key 90 Y 0.342
  P 7.5e-10 [6.8e-9], key 100 Y 0.294 P 3.7e-10 [7.3e-9]. Cultivation d1 = 5 end to end keeps 0.187 at 5e-4 with P at
  least 2.8e-10, so the end-to-end yield lead looks like 1.5x at matched P, pending tighter limits.


## 14:05 PDT Oct 12 check-in (scoreboard changed, Sohan told)
- Laptop alive (logs 14:00 PDT). Running R7H 8, R8G 3, R8S 4. Queue R8G 2, R8S 7, CMP 44, CULT 234. No new failures.
  Cloud disk 2.2 GB free.
- R8S SD6 design s8f (aligned cycles, early rounds and fan-outs, shift in the measurement tick, flagged copies, no end
  cycle), held out, restart, growth into 11x11, SD6 1e-3: laptop 2M Ymax 0.490, Y@1e-5 0.4515 (k8), Y@3e-6 0.438 (k3),
  Y@1e-6 0.416 (k1), Y@3e-7 0.328 (k0). Cloud 1.2M: 0.453 (k5) / 0.433 (k1) / 0.405 (k0). Beats cultivation d1 = 3
  (0.396 / 3.0e-6 at 0.30 / 0.023) at all three targets. Against dev22q g11 restart pool Y 0.35 64/949,770 vs
  0/373,645 (p 1e-9). Same 128 qudits.
- R8S SI1000 port s7f (dev17l + L6 + the same knobs, no end cycle): 1.2M, Y@1e-5 0.481 (k2), Y@1e-6 0.41 to 0.43 (k0),
  against R7D 0.442 / 0.375 / 0.312. Test against R7D's PL + R at Y 0.45: 44/2.48M vs 1/219k, p 0.11, not significant
  yet. s7fW2 (restart branch) census clean, chunks queued to price the restart.
- Idea 3 (fewer outer rounds) rejected: the outer decoder loses confidence (3x failures, 37% less yield at est 1e-5).
- R8G: dev18j SI1000 5e-4 end to end central P 2.8e-10 at Y 0.289 (D = 11) against cultivation d1 = 5's 0.187, but the
  90% limits are about 5e-9 and the pass's own outer-code X tail (family Q, built at 13:30) is not in yet. No claim.
- R7H still running (NOTES 13:16).


## R7H_transients result (14:20 PDT Oct 12). Report: R7H_transients/REPORT.md (saved from its final message)
- Mechanism: class P (a catalyst transient created after the pre-gate check, often in the 2p resonator idle of that
  check's measurement tick, removed after the gate, one in-gate detection masked by an ancilla fault, TL2 accepts the
  other, F = 1/2). Three faults reach est 1.3e-9. R7F's dev18j tables were about 2x low at strict cuts (5e-4).
  Class S: a transient seen once with that detection masked, plus 2 faults (outer completion or red-herring deviation).
- Fix: dh (second cycle on the other ancilla set at the second in-gate check point for the 6 X checks and 4 weak Z
  checks, 174 qudits, 225 ticks against 221) cuts family P 160x. dec_s (masked single crossings as Z hyper elements)
  moves S to est >= 1.2e-7 for 0.06% to 0.7% yield. dec_h rejected (13% yield). Fault distance at est <= 1e-8:
  dev18jrx 3, dh + dec_s 4, X_L 5. Census, decoder census and pair test clean.
- P(Y) per state, pass alone, 5e-4 SI1000, dh + dec_s: 0.352 3.3e-10 [5.3e-10], 0.343 1.5e-10 [3.5e-10], 0.332 9.7e-11
  [3.0e-10], 0.272 4.4e-11 [3.0e-10]. dev18jrx never below 3.4e-10. Cultivation d1 = 5 before escape 2.8e-10 at 0.362:
  dh + dec_s reaches it at 0.350 (97%). At 1e-3 P = 3e-9 needs Y 0.089 (dh) against 0.131, set by the outer decoder's
  own est, so cultivation keeps 1e-3. dev22j SD6: dh cuts family P 8.7e-7 -> 1.6e-9 at 5e-4 for 3% of yield, no table.
- Note: R7H's cleanup deleted the cloud chunks' fails.jsonl after pooling. ana/F_*.json keeps the pooled events.


## R8C_confirm launched (14:30 PDT Oct 12)
- Workflow wiuj66uj9, seeds 90001-90999 (designs) and 91001-91999 (cultivation reference), at most 8 laptop jobs.
- s8f (SD6) and s7f (SI1000) at 5e-4 and 2e-3 with restart and growth into 11x11, W2 check of the restart, census at
  each new p. Cultivation reference at those p through research-named run_cult.py jobs (existing samples: R7V chunks,
  c25/cult_exact 1e-3 and uniform d3 2e-3). After R8S reports, more 1e-3 s7f chunks to settle its SI1000 gain.
- Cultivation sample inventory (cloud c25/cult_exact): SI1000 d3 1e-3 6.65M attempts, d5 1e-3 30.8M, uniform d3 1e-3
  6.6M, d5 1e-3 22.4M, uniform d3 2e-3 3.64M. Laptop CULT queue: 234 jobs of 3300 s (67 each for d3 5e-4 SI1000 and
  uniform, 18-19 each for d5 2e-3, 6 per other point).


## 16:35 PDT Oct 12 check-in (corrections sent to Sohan)
- Laptop alive. Running R7H 2 (leftover), R8C 8, R8G 2, R8S 3. Queue R8C 2, R8S 1, CMP 44, CULT 234. No new failures.
  Cloud disk 1.7 GB free.
- R8C found a tie artifact in the cultivation d1 = 3 scoreboard: about 40% of accepted attempts share the maximal gap
  and that group holds failures, so a gap cut cannot reach below 2.6e-6 (SI1000) or 3.0e-6 (SD6) at 1e-3. R7D's
  cult_yap.py cut inside the tie in file order. Tie-safe cultivation at 1e-3 (R8C data/cult/merged_*.json):
  SI1000 d1 = 3 0.411 (k44) / 0.292 (k11) / not reached. uniform d1 = 3 0.395 (k33) / not reached / not reached.
  SI1000 d1 = 5 0.0333 / 0.0321 / 0.0314, 3e-7 0.0261. uniform d1 = 5 0.0504 / 0.0497 / 0.0449, 3e-7 0.0428.
  V/out d1 = 3 at 1e-5: 9.3k SI1000, 10.2k uniform. d1 = 5: 20.5k-26.2k SI1000, 17.8k-20.9k uniform.
- For verification (task 118): our own Y@P must be tie-safe too. R8S's merge8 cuts at bin edges (conservative). R7D's
  points.py rows (0.442 / 0.375 / 0.312 for dev17l + L6 + R) need a tie check. R8G notes the joint X gap cap at
  113.88 dB holds 61% of natural accepted rows of the deep design.
- R8S full s8f pool (40 chunks, 8.0M attempts, 7.12M after restart bookkeeping), grow:ZM+C with restart: Ymax 0.4897,
  Y@1e-5 0.4508 (k38, 3894 qudit-rounds per output), Y@3e-6 0.4124 (k11, 4256), Y@1e-6 0.3278 (k3, 5356), Y@3e-7
  0.3165 (k1). Beats both cultivation variants at every target. The one confident failure (82.6 dB, rank Y 0.168)
  is a 3-fault catalyst class (two X on d0 plus a Z-check SUM fault).
- R8S s7f (SI1000): laptop 2M 0.465 (k9) / 0.360 (k2) / 0.352 (k1), cloud 1M 0.447 (k4) / 0.224 / 0.224 (a 3-fault
  catalyst X class event at rank Y 0.224, the dev17l class of R7F). Not significant against R7D's PL + R. Wait for the
  R8S report.
- R8G (5e-4, 2D cut on pass est and growth key, all families P, Q, G, J, S): dh SI1000 Y at 2.8e-10 0.320 (D15) and
  0.323 (D11, V/out 7806), rest x20 0.283-0.288. dev18j 0.254-0.258. dev22j SD6 0.234-0.235 against cultivation's
  0.227 (rest x20 0.17). 1e-3: dev18j SI1000 D11 0.061 against at most 0.035, dev22j SD6 0.039 against at most 0.052.
  90% limits about 4e-9 per state (H and HX zero counts at 590k forced shots).
- Sohan told: the cultivation tie correction, the 8M SD6 table, the SI1000 caveat, R8G's trend with its limits.
- Next round idea (after R8S and R8G report): port the s8f/s7f schedule knobs, dh and dec_s to the deep designs
  (dev22j under SD6, dev18j under SI1000), the low-P regime where cultivation d1 = 5 still leads at 1e-3.


## R8G_growth result (17:10 PDT Oct 12). Report: R8G_growth/REPORT.md (saved from its final message), ana/score.txt
- Method: P per state = sum over forced classes (R7F/R7H pass classes plus Q = pass outer-code X chains, G = growth X
  chains, J = joint pass-growth chains) with exact weights, plus the decoder's own estimate for shots with no core
  (the rest). G validated against natural counts at 2e-3 and 1e-3. Direct counts over the estimate (growth key alone):
  2-3x low at key >= 20, 4-15x low at key >= 30-40. With a pass est cut at 1e-9 no natural failure is left (excess < 6x
  at 90%).
- Fix: cut on the pass est as well as the growth key (no qudits, no time), removes 85-100% of J at no yield cost.
- Scoreboard, Y at cultivation's pre-escape P (2.8e-10 at 5e-4, 3.3e-9 at 1e-3), central [rest x20], V/out:
  dh SI1000 5e-4: D11 0.323 [0.289] 7.8k, D15 0.320 [0.284] 9.2k. dev18j SI1000 5e-4: 0.258 [0.244] 9.8k.
  dev22j SD6 5e-4: 0.238 [0.182] 8.7k. dev18j SI1000 1e-3: D11 0.058 [0.040] 31.9k. dev22j SD6 1e-3: 0.039 [0.013] 37.9k.
  Cultivation d1 = 5 end to end: <= 0.187 / 11.8k (SI1000 5e-4), <= 0.227 / 11.5k (SD6 5e-4), <= 0.035 / 19.6k
  (SI1000 1e-3), <= 0.052 / 17.2k (SD6 1e-3), 463 qudits. Ours 241 (D11, 284 with separate qutrits) or 449 (492).
- Reading: SI1000 5e-4 dh beats d1 = 5 at matched P on yield, volume and qudits (holds with rest x20, fails with rest
  x100). SD6 5e-4 level at central, loses with rest x20. 1e-3: cultivation wins on volume everywhere and on yield under
  SD6. dev22j is limited by class Q (38x its SI1000 rate), dev18j by class P.
- Limits: no row reaches the target at the 90% upper limit (about 5e-9 per state, from H, HX, S zero counts at 590k
  forced shots). The (est, key) cut was chosen on the rows it is scored on. dev18j has no forced S class.


## Round 9 launched (17:15 PDT Oct 12)
- R9L_certify (workflow wnnxg2xlv, seeds 100001-100499, at most 5 laptop jobs): certify dh's SI1000 lead over
  cultivation d1 = 5 at 5e-4 (and 1e-3 if the central value allows) at the 90% level: pass-core classes bounded by R7H's
  12.6M pass-only pool, growth-coupled classes from R8G, cut fixed in advance or chosen on half the rows, rest bounded.
- R9D_deep (workflow wf5ue08bt, seeds 100501-100999, at most 6 laptop jobs): port R8S's schedule knobs, L6, dh and
  dec_s to dev22j (SD6) and dev18j (SI1000), attack class Q under SD6 within the 241-qubit footprint, evaluate end to end
  against cultivation d1 = 5 at 5e-4 and 1e-3.
- Still running: R8S_sd6 (report due about 19:50 PDT), R8C_confirm (5e-4 and 2e-3).


## R8S_sd6 result (17:55 PDT Oct 12). Report: R8S_sd6/REPORT.md (saved from its final message)
- SD6 s8f (dev22q with the compressed catalyst schedule, flagged copies, no end cycle, same 128 qudits), restart, 11x11
  growth, 8.2M held-out attempts: 0.450 (k39) / 0.404 (k11) / 0.328 (k3), V/out 3.9k at 1e-5 and 5.4k at 1e-6. At Y 0.30
  P 2.3e-7 [1.8e-6], at Y 0.40 2.6e-6 [5.3e-6]. Against dev22q + R at Y 0.35 64/950k vs 6/2.55M (p 1e-29).
- SI1000 s7f (dev17l + L6 + the s8f schedule), 4.4M: 0.449 (k19) / 0.396 (k5) / 0.319 (k1), V/out 6.8k. Against R7D's
  dev17l + L6 + R (0.442 / 0.375 / 0.312, 7.7k) no significant difference (p >= 0.3), Ymax 0.487 -> 0.514.
- Idle 636 -> 390 (-39%), catalyst-rule rejections 0.710 -> 0.504. Rejected: MX strip (confident 2-fault class, copy
  reset error plus one catalyst fault), fewer outer rounds (yield at est 1e-5 0.344 -> 0.21, 3x failures), late
  catalyst events (0.7%). Not built: smaller catalyst (no k = 1, d = 3 CSS qutrit code below 7 qutrits, the 7-qutrit
  colour code needs flags). Restart free for both. Confident failures need 3 catalyst faults (R7F's class).
- Note: R8S's report quotes the old cultivation d1 = 3 rows (0.023, 0.043). Tie-safe rows are in the 16:35 entry.

- 18:00 PDT: Sohan told the final R8S pooled table (tie-safe cultivation rows). R9V_verify launched (workflow wezxp7u46,
  cloud only, about 5 h): independent re-derivation of the 1e-3 compact scoreboard, ties on both sides, restart
  fairness, SD6 versus uniform and SI1000 parity, footprint, exact T, definitions of P and Y.


## R9V_verify result and NEW COMPARISON RULES (19:40 PDT Oct 12). Report: R9V_verify/REPORT.md, NOTES.md
Every number reproduces, but two accounting choices differ between the sides and change the verdict.
- SI1000 resonator rule. Our PIRs used protosim NoiseModel resonator='module' (the 2p resonator idle goes only to idle
  qudits of the module that measures or resets in that tick). GSJ's SI1000 (gen/_chunk/_noise.py), used for
  cultivation, charges 2p to every idle qubit in any tick with a measurement or reset. Report v9 listed this as an
  accounting choice. On s7f the missing terms add 0.28 (20%) to the summed catalyst fault rate per attempt and 0.32 on
  the qubits. Every SI1000 result of ours so far (R7D, R7F, R7H, R8G, R8S s7f, compact and deep) is module rule.
- Restart. Our quoted yields drop CPREP aborts from the attempt count (x1.124 SD6, x1.233 SI1000). The restart saves no
  volume and no time. Cultivation's injection aborts are as cheap (under 1% of an attempt) and were counted.
RULES for every head-to-head with cultivation from now on:
  1. SI1000 = GSJ's global resonator rule: build_protocol(..., resonator='global') (R9V_verify/code/mkg.py shows how
     with R8S's build8), decoders built from the global PIR.
  2. Yield per attempt with every abort counted on both sides (plain). Restart-folded yields only as a second view,
     with cultivation's injection aborts folded the same way (d1 = 3 at 1e-5: uniform 0.395 -> 0.481, SI1000 0.411 ->
     0.483).
  3. Tie-safe cuts on both sides. 4. V/out in R7V's units.
Corrected scoreboard at p = 1e-3 (per attempt, end to end, growth into 11x11):
- SD6 s8f 0.400 (k39) / 0.360 (k11) / 0.292 (k3), V/out 3.9k / 4.3k / 5.4k. Cultivation d1 = 3 0.395 / not reached
  (min P 3.18e-6 at Y 0.300) / not reached. d1 = 5 0.050 / 0.050 / 0.045. P at matched plain yield, ours vs d1 = 3:
  Y 0.25 2.4e-7 vs 3.8e-6, 0.30 1.4e-6 vs 3.2e-6, 0.35 2.4e-6 vs 5.0e-6 (9 in 2.87M vs 18 in 2.38M, p about 0.02),
  0.40 9.8e-6 vs 1.2e-5. Tie at 1e-5, win below, V/out 2.6x lower.
- SI1000 global twin of s7f (s7fg, R9V, 600k): own Y@1e-5 0.275 (k1), at s7f's cuts 0.297 / 0.250 / 0.196 (P at the last
  two unmeasured), V/out 5.55k / 6.61k / 8.44k. Cultivation d1 = 3 0.411 / 0.292 / not reached (min P 2.54e-6 at
  Y 0.258), d1 = 5 0.033 / 0.032 / 0.031. We lose at 1e-5 and 3e-6. Even the module rule per attempt gives 0.364 at 1e-5.
- Nothing of ours is below its target at the 90% level (P90 s8f 1.5e-5 / 5.6e-6 / 2.8e-6).
- Footprint caveats: the 241 is not laid out with qutrits and copies on patch sites. d = 11 against GSJ's grafted d = 15
  rests on GSJ Fig. 16. Cultivation peak live 14 / 38 before escape, 453 / 461 end to end.
- Not modelled: CC runs natively at rate p and qutrits carry qubit rates (in our favour). |omega^2> applies its gate
  half the time, so a gate costs two states (outside the stated goal of magic states).
Actions 19:35-19:45: stopped R8C (wiuj66uj9), R9L (wnnxg2xlv), R9D (wf5ue08bt). Killed their SI1000 module-rule cloud
runs by PID and two stale loops (R8S 24524, R7F 5093). Parked SI1000 laptop jobs in jobs/hold_R9fix (R9L x5, R9D f4 x3,
R8C s7f p001 x4). Left running (valid SD6): cloud R8C s8f SD6 2e-3 s90802 and s90811, R9D cloop.sh f_e4_5 (e4rx SD6
5e-4 forced, seeds 100521-523), laptop R9D w_e4_3a/b and n_e4_5a. Laptop R8C s7f p002 jobs still running (module rule).


## Round 10 launched (19:55 PDT Oct 12), all under the new rules
- Sohan told the R9V correction (SI1000 reverses under GSJ's rule, per-attempt yields, R8G's SI1000 lead withdrawn) and
  asked whether he considers the module rule physically right for the qutrit hardware (then we report both).
- R10A_si1000g (workflow w8angfg1s, seeds 101001-101999, at most 8 laptop jobs): compact SI1000 redesign under the global
  rule, measurement and reset tick alignment, target cultivation d1 = 3 per attempt (0.411 / 0.292 / not reached).
- R8C2_confirm (workflow w53mr0jo2, resumes R8C, at most 6 laptop jobs): SD6 s8f at 5e-4 and 2e-3 per attempt,
  cultivation references, SI1000 only from R10A's design.
- R9D2_deep (workflow wcrvru6xc, resumes R9D, at most 6 laptop jobs): SD6 deep e4 (DH + KN + 9x9 on dev22j) end to end
  at 5e-4 and 1e-3 against d1 = 5, SI1000 deep only with the global rule.
- R9L paused (its target was module rule).

## Pause and cloud reset (Oct 12 20:05 PDT to Oct 17 00:15 PDT)
- R10A_si1000g, R8C2_confirm and R9D2_deep all failed at about 20:05 PDT Oct 12 on the weekly usage limit (reset
  Oct 17 00:00 PDT), each after about 30 minutes of work.
- The cloud container was reset during the pause. Lost: @QCAT_ROOT@/data (all agent NOTES.md, code, data, ROUND*.md,
  BRIEF.md, FINAL_STACK.md, VERIFIED.md), @QCAT_ROOT@/root/home/claude/work/protosim (cloud builder, engine, runs, report), and
  @QCAT_ROOT@/root/tmp/claude-0/scratch (c25/cult_exact cultivation samples, t60t.py and other shared tools). Rebuilt from the session
  transcript: this GOAL.md (from 09:40 Oct 12 on) and the final reports of R7D, R7H, R8G, R8S and R9V.
- Survives on the laptop (@QCAT_ROOT@, $HOME/mnt/qcat in device_bash): the protosim mirror used by the worker ({PROTOSIM}),
  every agent's laptop folder under data/ (code copies, PIRs, outputs, hist summaries), the campaign and cultivation job
  outputs, jobs/ (queue, running, done, failed, hold_*).
- Laptop not connected at 00:15-00:20 PDT Oct 17.
RECOVERY PLAN (when the laptop is back):
  1. Inventory @QCAT_ROOT@ (protosim mirror path, data/ folders, jobs/queue and done since Oct 12, failures).
  2. Keep all agent notes and reports on the laptop from now on (@QCAT_ROOT@/data/<agent>/NOTES.md, REPORT.md, and
     @QCAT_ROOT@/data/ORCH/GOAL.md), so a cloud reset cannot wipe them. Copy this GOAL.md and the recovered reports there.
  3. Restore a cloud workspace from the laptop only where needed (protosim code, rebuild the engine), otherwise work in
     the laptop VM (device_bash) and the Windows worker.
  4. Relaunch R10A (SI1000 compact under GSJ's global rule), R8C2 (SD6 s8f at 5e-4 and 2e-3, cultivation references) and
     R9D2 (deep designs, SD6 first) under the NEW COMPARISON RULES above.

## Recovery done (05:35 PDT Oct 17)
- Laptop back at 05:22 PDT. The worker was restarted by Sohan at about 03:08 PDT (15 threads), runs CULT jobs, 30 done,
  0 failed by 05:24. The 15 CULT jobs cut on Oct 13 (1900000450-590) were moved from jobs/running back to jobs/queue.
- Cloud workspace restored from the laptop: @QCAT_ROOT@/root/home/claude/work/protosim (and thresh) and @QCAT_ROOT@/root/tmp/claude-0/scratch from
  @QCAT_ROOT@/root (paths rewritten back), engine rebuilt (engine/protosim and engine/protosim_v9, zero mode clean on
  dev22q), python stim 1.16.0, pymatching 2.4.0, ldpc 2.4.1 (sinter 1.15), highspy, numba. Agent laptop folders
  (code, R8S data, R10A pir, R8C data, R5C cult sampler) copied to @QCAT_ROOT@/data/<agent>/. Tarballs kept in
  @QCAT_ROOT@/data/ORCH/restore (root.tgz, code.tgz).
- GOAL.md and the recovered reports copied to @QCAT_ROOT@/data/ORCH/. From now on agents append their NOTES to the laptop too.
- 05:40 PDT Oct 17: launched R10A2_si1000g (workflow wiozfdusi, seeds 101001-101999, at most 8 laptop jobs) and
  R8C3_confirm (workflow ws05bw992, seeds 90001-91999 minus R8C's used ones, at most 6 laptop jobs). R9D2 (deep designs)
  waits until one of them reports, to keep the weekly usage in check.
- 05:58 PDT Oct 17: Sohan asked to stop all processes for 15 minutes. Stopped R10A2 (wiozfdusi) and R8C3 (ws05bw992).
  No agent processes were running in the cloud. The laptop worker can only be stopped at once by Ctrl+C in its window
  (jobs/STOP waits for the running 55-minute CULT jobs). Resume scheduled for 06:14 PDT.
- 06:15 PDT Oct 17: pause over. The worker had been stopped (heartbeat 05:59 PDT). Its 15 cut jobs (12 CULT, 3 R8C)
  went back to jobs/queue. Relaunched R10A2 (workflow wbevl8mnn) and R8C3 (workflow w5p7os8nf), each told to resume from
  its NOTES.md. Waiting for Sohan to restart the worker.
- R10A2 first notes (05:50): R10A's s10q (cat_sync, prep_sync, final_merge, soft catalyst preparation, global rule) on
  1M held-out attempts, per attempt, growth into 11x11: Ymax 0.444, Y@1e-5 0.352 (k4, V/out 5.6k), Y@3e-6 0.189 (a
  failure near Y 0.19-0.20 caps it). Global twin s7fg 0.275 at 1e-5. Cultivation d1 = 3 SI1000 0.411 / 0.292. Tick
  profile: s7fg 24 measurement or reset ticks and 1063 resonator-idle locations, s10q 17 and 780.

## 08:20 PDT Oct 17. Cluster batch 1 handed to Sohan
- Bundle C:\qcat\data\ORCH\cluster\qcat_cluster.tgz (11.3 MB, md5 b107e076bb49e52ba287c19afacd4a78, 1874 entries). 265 jobs:
  145 CULT (moved on the laptop to jobs/hold_cluster so they never run twice) and 120 CL1 s8f (p=1e-3 x60 seeds 120001+,
  5e-4 x40 seeds 121001+, 2e-3 x20 seeds 122001+, growth into 11x11). Clean-copy test in /tmp/claude-0/ctest passed for one
  s8f and one CULT job.
- Sohan uploads it to ~/LBL on physauth and runs it through his own Claude Code session there with the prompt I gave him.
  Results come back as results_batch1.tgz into C:\qcat\data\ORCH\cluster\. Then merge CULT .npz into R5C_campaign/cult/out
  and the CL1 hist/points into the s8f scoreboard.
- Laptop worker stopped since 05:59 PDT. 14 research jobs wait in jobs/queue (R8C noD, R10A s10q). Asked Sohan to restart it.

## 15:40 UTC (08:40 PDT) Oct 17 check-in
- Laptop worker still stopped (heartbeat 05:59 PDT). Queue 14 (R8C 6, R10A 8), running 0, no failures today. Cloud disk
  28 GB free. R8C3 runs s8f 2e-3 chunks on both cloud cores. R10A2 runs s10qc held-out growth with flip1-X.
- SD6 rows under the new rules (per attempt, tie-safe, R8C3 code/score8c.py, recomputed at this check-in):
  - 5e-4, s8f 20 chunks (4M attempts) vs cultivation d1=3 uniform (48 files, 82.7M): Y@1e-5 0.6596 (k34) vs 0.7126 (k633),
    Y@3e-6 0.6561 (k12) vs 0.6752 (k206), Y@1e-6 0.6539 (k4) vs 0.6424 (k68). V/out 2968-2993 vs 7364-8168. At Y 0.6424
    ours k0 of 2.57M (P90 9.0e-7) vs k68 of 53.1M, p 0.040. At Y 0.6596 ours P 1.06e-5 (k36) vs 2.22e-6 (k153).
    d1=5: 0.2269/0.2266/0.2264. Cultivation d1=3 wins yield at 1e-5 and 3e-6, ours wins at 1e-6 and on volume (2.7x).
  - 2e-3, s8f 7 chunks (1.4M) vs cultivation d1=3 uniform (6.21M): ours Y@1e-5 0.0647 (k1 of 90.6k, P90 4.3e-5), 3e-6 and
    1e-6 at 0.0545 (k0 of 76.3k, P90 3.0e-5), V/out 16.8k-20.0k. Cultivation never reaches 1e-5 (min P 1.47e-5 at Y
    0.0328, k5). At Y 0.0545 ours k0 vs cult k16 of 340k (P 2.8e-5), p 0.039. d1=5 Ymax 0.0028.
- SI1000: no new end-to-end rows. R10A2 candidate = s10q pass + flip1-X growth decoder, clean single-fault census and
  random pair test, held-out runs going. Cultivation SI1000 d3 2e-3 never reaches 1e-5 (min P 1.80e-5, k7, 8.04M).
- Sent these rows to Sohan at this check-in.

## 18:40 UTC (11:40 PDT) Oct 17 check-in
- Laptop unreachable (bridge down, agents report since about 09:07-09:25 PDT). Could not check the worker, the queue or
  results_batch1.tgz, and could not copy GOAL.md there. Cloud disk 27 GB free. Both agents still running.
- CORRECTION to the 15:40 SD6 2e-3 row (recomputed here with score8c.py): s8f 15 chunks (3.0M) has two confident
  failures (-71.5 dB s90143, -62.6 dB s90144, the 3-fault catalyst class, x8 from 1e-3). Y@1e-5 0.0527 (k2 of 158k,
  P 9.5e-6, P90 3.4e-5, V/out 20.6k). 3e-6 and 1e-6 not resolved (only 0.0087, k0 of 26k). Matched yield vs cultivation
  d1=3 uniform (never below 1.47e-5): 0.0328 1.52e-5 (k2) vs 1.47e-5 (k5), p 0.59. 0.0527 9.5e-6 (k2) vs 2.59e-5 (k15),
  p 0.051. 0.065 2.0e-5 vs 3.3e-5, p 0.10. Above Y 0.08 cultivation is better (0.10 9.2e-5 vs 4.8e-5).
- SI1000 1e-3, R10A2 s10q pass + flip1-X growth decoder, fresh held-out 1.2M (101101-4, 101107-8), recomputed here with
  score10.py: Y@1e-5 0.4012 (k5, P90 1.93e-5, V/out 4920), Y@3e-6 0.3117 (k1, P90 1.04e-5, V/out 6333), Y@1e-6 0.2289
  (k0, P90 8.38e-6, V/out 8623). Cultivation SI1000 d1=3: 0.411 (k44) / 0.292 (k11) / not reached, V/out 9.3k at 1e-5.
  Near tie at 1e-5, ours ahead at 3e-6 and 1e-6 (point estimates). Old decoder: 0.352 / 0.189 / 0.189.
- SI1000 5e-4, R8C3 s10q flip1-X, 4 chunks (800k, preliminary): 0.6711 (k5) / 0.6641 (k2) / 0.6613 (k1), V/out 3.4k,
  vs cultivation SI1000 d1=3 0.6971 / 0.6710 / 0.6373, V/out 7.3k-8.0k.
- Sent the correction and the SI1000 rows to Sohan at this check-in.

## ~12:00 PDT Oct 17. R10A2 finished (workflow wbevl8mnn), report saved to R10A_si1000g/REPORT.md
- Final design for SI1000: s10q pass (R10A, cat_sync, prep_sync, final_merge, cat_prep_info, cat_prep_soft, global rule)
  + flip1-X growth decoder (stack10/zsplit10.py, STACK_FLIP1=x). Census, random pairs, targeted copy-catalyst pairs clean.
- Fresh held-out 1.6M (101101-101108), recomputed by me with score10.py: Y@1e-5 0.4016 (k7, P90 1.83e-5, V/out 4916),
  Y@3e-6 0.3456 (k2, P90 9.6e-6, V/out 5713), Y@1e-6 0.2290 (k0, P90 6.3e-6, V/out 8621). P at Y 0.411 = 1.18e-5 (k9).
  vs cultivation SI1000 d1=3 0.411 (k44) / 0.292 (k11) / not reached. Lose 1e-5 by 0.009, win 3e-6, 1e-6 unconfirmed.
  Restart-folded view: cultivation 0.483 at 1e-5 and about 0.34 at 3e-6, so we lose 1e-5 clearly and tie 3e-6 there.
- Rejected: p1 (extra 7x7 round), fewer catalyst cycles s10e4/s10f4 (2-fault F = 0.5 classes), fin_sync s10f.
- Open lever per R10A2: about 2.5% more yield at the same failure rate is needed at 1e-5. Copy flags reject 21% of
  attempts and the catalyst rule 34%. Six of the eight >40 dB failures are pass failures the ideal-round decoder also
  makes.
- R10A2's laptop jobs (queue: flip1-X paired re-decodes 101001-5, fresh 101006-8 both ways, census f; hold_R10A: s8f
  flip1-X re-decodes 88201-3, both-sector flip job) wait for the laptop worker.
- Launched R11Y_yield (workflow wc9srjf1a, run wf_f347bef2-543, folder R11Y_yield): yield recovery through soft copy
  flags, the catalyst rule and a combined acceptance score. Primary target SI1000 1e-3 (>= 0.411 at 1e-5, >= 0.292 at
  3e-6), then SD6 and SI1000 at 5e-4. Seeds: training 103001-103999 / 105001-105499 / 106001-106499, held-out
  104001-104999 / 105501-105999 / 106501-106999. Cloud only (laptop unreachable), at most 2 heavy processes.

## ~13:00 PDT Oct 17. R8C3 finished (workflow w5p7os8nf), report saved to R8C_confirm/REPORT.md, boards recomputed (code/final.sh)
- SD6 5e-4 (s8f 4M): 0.6596 (k34) / 0.6561 (k12) / 0.6539 (k4) vs cult d1=3 uniform 0.7126 (k633) / 0.6752 (k206) /
  0.6424 (k68). Restart-folded: ours 0.699 / 0.696 / 0.693 vs folded 0.786 / 0.745 / 0.709, so folding moves even the
  1e-6 row to cultivation.
- SD6 2e-3 (s8f 16 chunks, 3.2M): Y@1e-5 0.0472 (k2, P90 3.5e-5), 3e-6 and 1e-6 unresolved. Cult d1=3 never reaches
  1e-5 (min P 1.47e-5, k5). Cultivation lower P from Y 0.08 and higher Ymax (0.292 vs 0.180). Floor set by the 3-fault
  catalyst class (two confident failures, -71.5 and -62.6 dB).
- SI1000 5e-4 (s10q flip1-X, 13 chunks, 2.6M, seeds 90051-90063): 0.6651 (k21) / 0.6628 (k6) / 0.6388 (k1), V/out 3.4k-3.6k,
  Ymax 0.685 vs cult SI1000 d1=3 0.697 (k681) / 0.671 (k166) / 0.637 (k88), V/out 7.3k-8.0k. Lose 1e-5, lose 3e-6 by
  0.008, tie 1e-6. Confident failures at -93.5 and -58.4 dB.
- SI1000 2e-3 (s10q, 1 chunk 200k, seed 90151): no failure to Y 0.072 (14k kept, P90 1.6e-4), 1.0e-4 (k2) at Y 0.10,
  Ymax 0.179 vs cult never below 1.8e-5 (k7), 7.1e-5 at 0.10, Ymax 0.272. Unresolved.
- Verdict: qudits and volume hold everywhere (128 pass, 241-266 end to end vs 453-461, V/out 2.1-2.7x lower). Fidelity
  and yield together hold only at SD6 1e-3 (near miss at SI1000 1e-3). Limits: Ymax about 0.685 at low p (R11Y works on
  it) and the 3-fault catalyst class at high p.
- Unrun: cloud s8f 2e-3 s90135-90138. Laptop queue still holds s8f s90111-90114 and s90011-90012 (R8C), 8 R10A jobs.

## 21:45 UTC (14:45 PDT) Oct 17 check-in
- Laptop bridge still down (remote-devices tools gone since about 11:40 PDT). Cloud disk 25 GB free. Only R11Y runs
  (2 growth processes). R10A2 and R8C3 are finished. Their finals went to Sohan at about 12:00 and 13:00 PDT.
- R11Y (NOTES M0-M7): rejections in s10q at SI1000 1e-3 are copy flags 21.1% and the catalyst rule (early persistent
  catalyst errors 40% of all rows, fatal without a correction before gate 2). Candidates so far:
  - PC, a preparation correction (RTDEC LUT3 at t23, no qudits): unflagged production 0.4143 -> 0.4227 on training.
    Checks clean with SF0 at SI1000 1e-3. Held-out PC chunks 104002+ running (first chunk Ymax 0.4543 vs 0.444).
  - SF0, keep flagged rows whose catalyst detectors are all silent: on R10A2's spent 1.6M 0.4134 / 0.3559 / 0.2363 (screen
    only). Clean at SI1000. Rejected at SD6 (held-out confident F = 0 failure at 107.4 dB with two faults, not reproduced
    by census or pairs).
  - Rejected: SF1, combined summed-probability score, C with one residual (two confident F = 1/2 failures), three-cycle
    preparation, PI at SD6 (targeted pairs give F = 0 at 23-32 dB, the cut sits at 25-30 dB).
  - SD6 5e-4 PC-lite held-out 1.6M: 0.6628 (k13) / 0.6556 (k3) / 0.6548 (k1), a small gain over s8f.
- No decision-quality scoreboard change yet, so no message to Sohan.

## 00:45 UTC Oct 18 (17:45 PDT Oct 17) check-in. SI1000 1e-3 beats cultivation d1=3 at all three targets (point estimates)
- Laptop bridge still down. Cloud disk 24 GB free. R11Y runs 2 processes (more 1e-3 PC chunks).
- R11Y candidate s10qP2 = s10q + PC (preparation correction, RTDEC LUT3 at t23 when both preparation cycles agree)
  + SF0 (flagged rows kept when every catalyst detector is silent) + flip1-X growth. Checks at SI1000 1e-3 clean: zero
  mode, census (PC and SF0 rows, full PC census at pass level), random pairs 60k + 600k, targeted pairs 60k + 300k.
- Held-out SI1000 1e-3, 1.2M (104002, 104003, 104005, 104007, 104009, 104011), recomputed with score10.py on
  R11Y_yield/data/histSF0_P_1e3.json: Y@1e-5 0.4364 (k6, P90 2.0e-5, V/out 4590), Y@3e-6 0.3660 (k1, P90 8.9e-6, V/out
  5473), Y@1e-6 0.3577 (k0, P90 5.4e-6, V/out 5601), Ymax 0.4678. At Y 0.411: 6.1e-6 (k4 of 493k). PC alone 0.4239 /
  0.3553 / 0.3472. vs cultivation SI1000 d1=3 0.411 (k44) / 0.292 (k11) / not reached. Restart-folded: cultivation
  0.483 at 1e-5, so that row is lost in the folded view.
- Held-out SI1000 5e-4, 1.2M (106501-106506), recomputed with score8c.py on histSF0_P5.json: 0.6871 (k10) / 0.6824 (k2) /
  0.6585 (k0, P90 2.9e-6), V/out 3.3k-3.5k vs 0.6971 (k681) / 0.6710 (k166) / 0.6373 (k88). Matched-yield tests not
  significant (p 0.12-0.40). Folded cultivation 0.755 / 0.727 / 0.691.
- Caveat: SF0 was rejected at SD6 after a held-out two-fault F = 0 failure (107.4 dB) that census and pairs did not
  reproduce. Sent all of this to Sohan.

## ~19:40 PDT Oct 17. R11Y finished (workflow wc9srjf1a), report saved to R11Y_yield/REPORT.md
- Adopted for SI1000: PC (preparation correction, RTDEC at t23 applied in the t25 TZ/TZI tick, negated X-check sign)
  + SF0 (flagged attempts kept when every catalyst detector is silent) on s10q + flip1-X. Circuit s10qP2 (pir/s10qP2,
  pir/s10qP2_5). Checks clean: zero mode, full pass census (119,730 rows), growth census of PC rows, random pairs
  60k + 600k, targeted copy-catalyst pairs 60k + 300k.
- SI1000 1e-3 held-out 5.0M (25 chunks 104002-104029), recomputed with score10.py: Y@1e-5 0.4300 (k24, P90 1.47e-5,
  V/out 4661), Y@3e-6 0.3906 (k6, P90 5.39e-6, V/out 5130), Y@1e-6 0.3661 (k2, P90 2.91e-6, V/out 5474), Ymax 0.4682.
  At cultivation's yields: Y 0.411 P 3.77e-6 (k9 of 2.06M, P90 6.9e-6), Y 0.292 k0 of 1.46M (P90 1.58e-6). Conditional
  binomial vs cultivation d1=3 (its kept counts taken as k/P, an upper bound, so conservative): p 0.012 at 0.411,
  0.025 at 0.292. vs the s10q+flip1-X design at Y 0.411: p 0.014. Restart-folded: cultivation 0.483 / 0.342, so we lose
  1e-5 and win 3e-6 and 1e-6 in that view. One SF0 failure above the 1e-5 cut in 64,277 SF0 rows (42.5 dB).
- SI1000 5e-4 held-out 1.2M: 0.6871 (k10) / 0.6824 (k2) / 0.6585 (k0) vs 0.6971 / 0.6710 / 0.6373.
- SD6: no change passed its checks (PI fails targeted pairs, SF0 has a held-out two-fault F = 0 failure). PC-lite at
  5e-4 0.6628 (k13) / 0.6556 (k3) / 0.6548 (k1), not significant.
- Rejection classes (SI1000 1e-3): copy flags 21.1%, early persistent catalyst errors 40.0% (Z only 6.4%, X only 5.8%),
  changed Z checks between preparation cycles 8.4%, C candidates 13.5%. SD6 5e-4: CPREP 5.7%, flags 8.4%, early
  persistent 14.2%. Open levers: real-time catalyst correction of early persistent errors (Z safe, X needs a posterior,
  catalyst distance 3), copy flags and resets inside existing MR ticks.

## 07:40 UTC Oct 18 (00:40 PDT). Container restart stopped R12R (workflow wa5kbdi51) at about 00:30 PDT. Files kept.
- Laptop bridge: MCP back but the device is not connected (one try). Cloud disk 17 GB free.
- R12R NOTES M0-M8 (19:30 to 00:16 PDT):
  - SF0 under SI1000 has the SD6 two-fault class (a copy stuck for its last use plus an X^2 on a completing catalyst
    qutrit), confident F = 0 at 56-102 dB, rate about 1e-8 per attempt. Rule adopted: cap the SF0 rows' growth score at
    53 dB, so they stay in the 1e-5 and 3e-6 rows and leave the 1e-6 row. SI1000 1e-3 PC + SF0 (cap 53), held-out 5.0M:
    0.4300 (k24) / 0.3906 (k6) / 0.3555 (k2, P90 3.0e-6).
  - Real-time catalyst correction: RC-A (every X-check deviation) rejected (two-fault classes at 40-50 dB). X-type
    correction ruled out (posterior of an X-logical completion 1-3% per row). RC-2 (weight-1 two-check Z syndromes
    only, RTDEC at the five pass slots, pir/s10qR2, pir/s10qR25, pir/s8fR25) is clean in census and pair tests but its
    rows fail about 60x more often per row at real noise (three-fault classes): not adopted at 1e-3.
  - SI1000 5e-4, PC + RC-2 + SF0, held-out 6.0M (108501-108530), recomputed by me with score8c.py and the SF0 cap at
    53 dB: 0.6998 (k53, P90 1.5e-5) / 0.6939 (k15, P90 5.1e-6) / 0.6530 (k4, P90 2.0e-6), V/out 3.3k-3.5k (uncapped 1e-6
    row 0.6711 (k5)). vs cultivation SI1000 d1=3 0.6971 (k681) / 0.6710 (k166) / 0.6373 (k88). Matched yield: Y 0.6971
    5.5e-6 (k29 of 4.18M, P90 8.9e-6) vs 1.0e-5, p 5e-5. Y 0.6710 1.84e-6 (k9) vs 3.18e-6, p 0.028. Y 0.6373 2.0e-7 (k1)
    vs 1.0e-6, p 0.012. Restart-folded cultivation 0.755 / 0.727 / 0.691, so we lose all three in that view.
  - Copy flags: per-use flags raise the flag rate. Reading p0 and p2 copies earlier saves about 0.3% per copy. Not built.
  - Was running at the restart: held-out RC-2 at SI1000 1e-3 (108001-108008) to document it there.
- SI1000 now beats cultivation d1 = 3 at all three targets at 1e-3 (PC + SF0) and at 5e-4 (PC + RC-2 + SF0), per attempt.
  The circuit variant depends on p (RC-2 only at 5e-4). SD6 5e-4 is the main remaining gap.
- Sent the SI1000 5e-4 win, the SF0 cap and the open items to Sohan at 07:45 UTC Oct 18.
- Relaunched as R12R2_rtcorr (workflow wsecgcwyx, run wf_8e97264e-2dc, same folder R12R_rtcorr): SD6 5e-4 first
  (PC-lite + RC-2 + SF0 capped on s8f, the s10qP2 family under SD6, the cause of the PI failure), then final capped
  boards. New seeds if needed: 111001-111999 training, 112001-112999 held-out. Up to about 6 hours.

## 10:40 UTC Oct 18 (03:40 PDT) check-in. SD6 gains from R12R2 (NOTES M9-M20)
- Container up 3 h (no new restart). Laptop device not connected (one try). Cloud disk 9.1 GB free, falling about
  2.7 GB per hour (R12R_rtcorr/out/sd6 7.7 GB). If it drops under 4 GB, gzip finished-analysis jsonl (R12R out/t1/*/u,
  out/ptR/rawfl.jsonl, R11Y out/chkBig/pr/u).
- SD6 5e-4, adopted PIG0 + PC + RC-2 + SF0 (cap 53) on s8fP2IR2 (fixed before held-out), held-out 6.0M (110001-110030),
  recomputed with score8c.py: 0.7049 (k54, P90 1.5e-5) / 0.6987 (k14, P90 4.8e-6) / 0.6896 (k5, P90 2.2e-6), V/out 3.0k,
  vs cultivation uniform d1=3 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68). Matched yield: 0.6752 8.0e-7 (k4) vs 3.0e-6,
  p 0.0011. 0.6424 1.9e-7 (k1) vs 8.3e-7, p 0.048. 0.7126 cultivation better. Restart-folded ours 0.7219 / 0.7155 /
  0.7062 vs 0.7860 / 0.7448 / 0.7086. PIG0 = PI preparation with the Z-change guard, plus Z-change-only rows whose later
  catalyst detectors are silent. The PI failure at SD6 was a cycle-2 readout error setting a wrong gauge.
- SD6 1e-3, s8fP2I_0.001 (PI + PC, no RC) with PIG0 + SF0 (cap 53), held-out 3.2M (110501-110516), recomputed with
  score10.py: 0.4356 (k15) / 0.3499 (k3) / 0.2881 (k1) vs 0.395 / not reached / not reached.
- Rejected at SD6: RC-A uncapped (about 1e-6 per attempt of confident RC failures), the mixed guard, the s10q family
  under SD6 (about 0.06 less Ymax). SD6 stuck-copy class of SF0 about 1.7e-7 per attempt at 5e-4 (the 53 dB cap does not
  remove it at SD6 because the cuts sit at 38-45 dB).
- Running: round 2 for the SD6 5e-4 1e-5 row, RC-A + PIG0 + SF0 + one-check RC cap at 33 dB (checks passed), held-out
  110031-110060. Training screen gave Y@1e-5 0.7236 (k3, 400k).
- Sent the SD6 rows to Sohan at 10:40 UTC.

## 12:30 UTC Oct 18 (05:30 PDT). R12R2 finished (workflow wsecgcwyx). GOAL MET PER ATTEMPT AT 1e-3 AND 5e-4, BOTH NOISE MODELS
Report saved to R12R_rtcorr/REPORT.md. Every board recomputed by me. SF0 cap 53 dB everywhere. RC only at 5e-4.
| setting | design, held-out | 1e-5 | 3e-6 | 1e-6 | V/out | cultivation d1=3 |
| SI1000 1e-3 | PC + SF0, 5.0M (104002-104029) | 0.4300 k24 | 0.3906 k6 | 0.3555 k2 | 4.7k-5.6k | 0.411 / 0.292 / none |
| SI1000 5e-4 | PC + RC-2 + SF0, 6.0M (108501-108530) | 0.6998 k53 | 0.6939 k15 | 0.6530 k4 | 3.3k-3.5k | 0.6971 / 0.6710 / 0.6373 |
| SD6 1e-3 | PIG0 + PC + SF0, 3.2M (110501-110516) | 0.4356 k15 | 0.3499 k3 | 0.2881 k1 | 4.1k-6.3k | 0.395 / none / none |
| SD6 5e-4 | RC-A + one-check cap 33 dB + PIG0 + PC + SF0, 6.0M (110031-110060) | 0.7231 k56 | 0.6853 k11 | 0.6743 k4 | 3.0k-3.2k | 0.7126 / 0.6752 / 0.6424 |
- SD6 5e-4 matched yield (round 2): 0.7126 4.9e-6 (k26, P90 7.9e-6) vs 1.08e-5, p 5e-7. 0.6752 1.1e-6 (k5, P90 2.3e-6) vs
  3.0e-6, p 0.004. 0.6424 2.6e-7 (k1, P90 1.0e-6) vs 8.3e-7, p 0.048. Round 1 (RC-2, 110001-110030) 0.7049 / 0.6987 /
  0.6896 is the other reported board.
- At cultivation's own yields our 90% limit sits below the target at: SI1000 1e-3 (1e-5 and 3e-6), SI1000 5e-4 (1e-5),
  SD6 5e-4 (1e-5 and 3e-6). On our own target rows P90 is about 1.5x the target, as for cultivation.
- Restart-folded view: we lose every 1e-5 row and all three rows at 5e-4. We keep 3e-6 and 1e-6 at 1e-3.
- Qudits 128 in the pass, 241 or 266 end to end, vs 453 or 461. V/out 2.0-2.6x lower.
- Open: restart-folded view, 2e-3 (3-fault catalyst class), certification-scale statistics. The cluster batch 1 CL1 jobs
  run the old s8f and are now obsolete. Its 145 CULT jobs are still useful.
- No agent running. Asked Sohan what comes next.

## 13:35 UTC Oct 18 (06:35 PDT) check-in
- Container restarted again (up 0 min at 13:31), files intact. No agent running. Laptop device not connected (one try).
- Backup for the laptop staged in persistent session storage: /mnt/user-data/outputs/orch/backup_results_2026-10-18.tgz
  (5.8 MB: GOAL.md, REPORT and NOTES of R10A2, R11Y, R12R, R8C3, their code, final PIRs, LUTs and hist summaries) and
  /mnt/user-data/outputs/orch/GOAL.md. Commit both to @QCAT_ROOT@/data/ORCH/ when the laptop is back.
- No new results since the 12:30 UTC message. No further check-ins scheduled. Waiting for Sohan's choice of next step.

## Oct 19 2026, 07:35 PDT. Handoff set up on the physics lab nodes (Claude Code)
- BASE is `@QCAT_ROOT@` on the physics shared home. The four final boards reproduce exactly.
- Held-out pools of the four final designs start with SD6 and SI1000 at $5\times10^{-4}$, seeds from 130101, 150 seeds (30M attempts) per design. Seed blocks, settings and the log are in `CC_NOTES.md`.
- Nodes in use: hertz and glaser (7 cores). Ten more lab nodes refuse our key after a reinstall, and three are down.

## Oct 19 2026, 10:15 PDT. Larger held-out pools at $5\times10^{-4}$, about 50 chunks per design (Claude Code)
- SD6 (RC-A, one-check cap, PIG0, PC, SF0), pooled 16.6M: 0.7230 (k157) / 0.6850 (k40) / 0.6469 (k10), V/out 2962-3310, against cultivation $d_1=3$ 0.7126 / 0.6752 / 0.6424. At cultivation's yields: $p=9\times10^{-15}$, $5\times10^{-4}$ and 0.09. The $10^{-6}$ row fell from 0.6743 to 0.6469.
- SI1000 (PC, RC-2, SF0), pooled 16.4M: 0.6999 (k142) / 0.6947 (k41) / 0.6624 (k11), V/out 3301-3488, against 0.6971 / 0.6710 / 0.6373. At cultivation's yields: $p=10^{-13}$, $4\times10^{-7}$ and $10^{-5}$.
- Restart-folded view: we still lose all three rows at $5\times10^{-4}$. Details in `CC_NOTES.md`. The pools continue to 100 chunks per design.

## Oct 19 2026, 12:45 PDT. Final held-out pools at $5\times10^{-4}$, 100 chunks per design (Claude Code)
- SD6 (RC-A, one-check cap, PIG0, PC, SF0), pooled 26.0M: 0.7229 (k244) / 0.6847 (k62) / 0.6733 (k21), V/out 2962-3181, against cultivation $d_1=3$ 0.7126 / 0.6752 / 0.6424. At cultivation's yields: $p=7\times10^{-20}$, $1.6\times10^{-6}$ and 0.021. Our pool alone (20.0M) gives 0.7228 / 0.6844 / 0.6468.
- SI1000 (PC, RC-2, SF0), pooled 26.0M: 0.6999 (k227) / 0.6954 (k66) / 0.6649 (k22), V/out 3301-3475, against 0.6971 / 0.6710 / 0.6373. At cultivation's yields: $p=10^{-21}$, $8\times10^{-10}$ and $10^{-6}$. Our pool alone gives 0.6999 / 0.6955 / 0.6852.
- The $10^{-6}$ yield rows are sensitive to a few failures, so we read that comparison from the matched-yield test.
- Restart-folded view: we still lose all three rows at $5\times10^{-4}$ for both noise models.
- Figures: `cc/figs` (yield against infidelity, its restart-folded view, and a two-point sketch against $p$). Details in `CC_NOTES.md`.

## Oct 20 2026, 02:30 PDT. SD6 at $10^{-3}$, larger held-out pool at 50 chunks (Claude Code)
- SD6 (PIG0, PC, SF0), pooled 13.2M: 0.4315 (k65) / 0.3372 (k15) / 0.2755 (k4), against cultivation $d_1=3$ 0.395 / none / none. The two lower rows settled from 0.3499 and 0.2881 (k3 and k1 before).
- At cultivation's yield 0.395 our $P$ is $5.9\times10^{-6}$ with P90 $8.6\times10^{-6}$, below its $10^{-5}$.
- Restart-folded: we lose $10^{-5}$ (0.4519 against 0.481) and keep the other two. The pool continues to 150 chunks.

## Oct 20 2026, 02:50 PDT. SI1000 at $10^{-3}$, larger held-out pool at 50 chunks (Claude Code)
- SI1000 (PC, SF0), pooled 15.0M: 0.4285 (k72) / 0.3933 (k21) / 0.3498 (k6), against cultivation $d_1=3$ 0.411 / 0.292 / none. The old rows (0.4300 / 0.3906 / 0.3555) hold.
- At cultivation's yields our $P$ is $5.3\times10^{-6}$ (P90 $7.5\times10^{-6}$) at 0.411 and $2.3\times10^{-7}$ (P90 $8.9\times10^{-7}$) at 0.292.
- Restart-folded: we lose $10^{-5}$ (0.4285 against 0.483) and keep the other two. Board script `cc/assemble3_cc.sh`. The pool continues to 150 chunks.

## Oct 20 2026, 10:30 PDT. Final SD6 pool at $10^{-3}$, 150 chunks (Claude Code)
- SD6 (PIG0, PC, SF0), pooled 33.2M: 0.4344 (k163) / 0.3602 (k41) / 0.2956 (k12), against cultivation $d_1=3$ 0.395 / none / none. The old final rows (0.4356 / 0.3499 / 0.2881) hold. The 50-chunk dip in the lower two rows was noise.
- At cultivation's yield 0.395 our $P$ is $4.6\times10^{-6}$ with P90 $6.3\times10^{-6}$.
- Restart-folded: we lose $10^{-5}$ (0.4549 against 0.481) and keep the other two.

## Oct 20 2026, 10:40 PDT. Final SI1000 pool at $10^{-3}$, 150 chunks (Claude Code)
- SI1000 (PC, SF0), pooled 35.0M: 0.4286 (k171) / 0.3920 (k49) / 0.3441 (k15), against cultivation $d_1=3$ 0.411 / 0.292 / none.
- At cultivation's yields our $P$ is $5.1\times10^{-6}$ (P90 $6.9\times10^{-6}$) at 0.411 and $6.1\times10^{-7}$ (P90 $1.15\times10^{-6}$) at 0.292.
- Restart-folded: we lose $10^{-5}$ (0.4286 against 0.483) and keep the other two.

## Oct 20 2026, 12:40 PDT. Final held-out pools at $5\times10^{-4}$ (150 chunks) and $10^{-3}$ (Claude Code)
- SD6 $5\times10^{-4}$, pooled 36.0M: 0.7229 (k332) / 0.6849 (k85) / 0.6740 (k29) against 0.7126 / 0.6752 / 0.6424. At cultivation's yields $p=2\times10^{-26}$, $4\times10^{-10}$ and $6\times10^{-4}$.
- SI1000 $5\times10^{-4}$, pooled 36.0M: 0.6999 (k314) / 0.6953 (k91) / 0.6846 (k32) against 0.6971 / 0.6710 / 0.6373. At cultivation's yields $p=10^{-27}$, $5\times10^{-14}$ and $3\times10^{-7}$.
- SD6 $10^{-3}$, pooled 33.2M: 0.4344 / 0.3602 / 0.2956 against 0.395 / none / none. SI1000 $10^{-3}$, pooled 35.0M: 0.4286 / 0.3920 / 0.3441 against 0.411 / 0.292 / none.
- We keep all twelve yield rows. Volume per output is 2.2 to 2.6 times lower at $5\times10^{-4}$. In the restart-folded view we lose all three rows at $5\times10^{-4}$ and the $10^{-5}$ row at $10^{-3}$.
- Graphs: `cc/figs` with every final pool. Next: the sweep in $p$, which waits on the q rule.

## Oct 21 2026, 00:20 PDT. q-rule validation for the sweep in p (Claude Code)
- Five training chunks per final design at its own $p$, five q each over a factor 16. Yield at $P\le10^{-5}$: sd6RA 0.7207 at every q, siR2 0.7026 at every q, sd6P 0.4349-0.4381, siP 0.4330-0.4334, with 4 to 9 failures at the cut.
- q does not move the score within a factor 16, so the rule keeps the tuned value everywhere. Suggestion: use $q_0(p)$ scaled linearly with $p$ for the whole sweep and skip the 80 core-hours of tuning. Details in `CC_NOTES.md`.
