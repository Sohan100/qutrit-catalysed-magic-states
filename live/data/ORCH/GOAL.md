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
- The cloud container was reset during the pause. Lost: /tmp/claude-0/decstudy (all agent NOTES.md, code, data, ROUND*.md,
  BRIEF.md, FINAL_STACK.md, VERIFIED.md), /home/claude/work/protosim (cloud builder, engine, runs, report), and
  /tmp/claude-0/scratch (c25/cult_exact cultivation samples, t60t.py and other shared tools). Rebuilt from the session
  transcript: this GOAL.md (from 09:40 Oct 12 on) and the final reports of R7D, R7H, R8G, R8S and R9V.
- Survives on the laptop (C:/qcat, $HOME/mnt/qcat in device_bash): the protosim mirror used by the worker ({PROTOSIM}),
  every agent's laptop folder under data/ (code copies, PIRs, outputs, hist summaries), the campaign and cultivation job
  outputs, jobs/ (queue, running, done, failed, hold_*).
- Laptop not connected at 00:15-00:20 PDT Oct 17.
RECOVERY PLAN (when the laptop is back):
  1. Inventory C:/qcat (protosim mirror path, data/ folders, jobs/queue and done since Oct 12, failures).
  2. Keep all agent notes and reports on the laptop from now on (C:/qcat/data/<agent>/NOTES.md, REPORT.md, and
     C:/qcat/data/ORCH/GOAL.md), so a cloud reset cannot wipe them. Copy this GOAL.md and the recovered reports there.
  3. Restore a cloud workspace from the laptop only where needed (protosim code, rebuild the engine), otherwise work in
     the laptop VM (device_bash) and the Windows worker.
  4. Relaunch R10A (SI1000 compact under GSJ's global rule), R8C2 (SD6 s8f at 5e-4 and 2e-3, cultivation references) and
     R9D2 (deep designs, SD6 first) under the NEW COMPARISON RULES above.
