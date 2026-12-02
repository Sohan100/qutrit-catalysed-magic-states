# R12R_rtcorr NOTES (SF0 safety under SI1000, real-time catalyst correction, fewer copy flags)

## M0 (Oct 17 19:30 PDT) start
- Read GOAL.md (R9V rules, Oct 17 sections), R11Y REPORT and NOTES, R10A, R8C, R8S, R7D reports, protosim spec, core/ir.py.
- Laptop: not tried yet (unreachable since about 09:07 PDT). Cloud: 2 cores, 23 GB free.
- Seeds: SI1000 1e-3 training 107001-107499 (checks 1074xx), held-out 108001-108499. SI1000 5e-4 107501-107999 /
  108501-108999. SD6 5e-4 109001-109499 / 110001-110499. SD6 1e-3 109501-109999 / 110501-110999.

## M1 (Oct 17 19:45 PDT) the SD6 SF0 failure is a stuck copy plus one catalyst fault, not an outer check fault
- Replayed held-out SD6 5e-4 seed 105504 shot 89510 (s8fP2I PIR) with engine logf=1. Its two faults are
  QXERR on copy p0_c1 at t35 (its reset right before its only use, column 6 of gate 1, CC at t38-40 on d3, d6, d8)
  and TDEP1 X^2 on cat.d7 at t38. The detectors 206 (flag) and 262 (o_x22) are consequences, not fault sites.
- Mechanism: the stuck copy applies C-hat on its group B = {d3, d6, d8} in every branch. The cycle projects it onto a
  Pauli on B. With the X^2 on d7 the projected Pauli times X^2_d7 can be a weight-3 X logical ({6,7,8} or {3,7,8}),
  which no check sees. Forced on the zero-rate twin (400 outcome draws): catalyst silent in 6, F = 0 in 4 (det
  {206, 262}, Z on o_d45 from the final-check coset), F = 1 in 2.
- Completing qutrits per group (from the min-weight logical supports): c1 group {3,6,8}: X via d7, Z via d0, d1.
  c2 group {0,1,7}: X via d2, d5, Z via d4. A Z-logical completion shifts lambda and is rejected.
- SI1000 s10qP2 has the same groups, but each copy is reset once (t12) and serves five columns, so a stuck copy
  usually hits several layers. Exposure is largest for an X error between a copy's last two uses.

## M2 (Oct 17 20:05 PDT) task 1: SF0 under SI1000 has the same two-fault class, at a small rate
- Method: engine strat k=2 restricted to a location set (engine key locs=), real SI1000 1e-3 rates, abort=0, fault
  lists logged (logf=1); SF0 rows (flag fired, every catalyst detector silent, production rule) decoded by R11Y's
  t60s (pass level) and the growth decoder without growth noise (code/t1strat.sh, out/t1).
- A1, copies + all catalyst data (1M, seed 107401, 460k copy-catalyst pairs): 11,576 SF0 rows, 8 failures, all
  outer X failures at gX <= 9.6 dB (two faults on column qubits through the fan-out CZ).
- B1, copies + outer X checks, the pairs the task names (1M, seed 107403, 250k copy-check pairs): 39,813 SF0 rows,
  1 failure at gX 5.8 dB. The literal flag-plus-outer-check pair gives nothing confident.
- M1, the stuck-copy windows (copy faults between the last two uses of each copy, completing-qutrit faults from the
  use to the next cycle; 707 locations, 3M, seed 107402, 1.46M copy-catalyst pairs): 7,055 SF0 rows, 54 failures,
  52 below 21 dB and two confident ones with F = 0:
  QDEP2 YY on (o_d17, p0_c1) at t106 (stuck for its last use, CC t121-125) + X^2 on cat.d7 at t116, gaps 56.0/56.5 dB;
  QDEP2 ZY on (o_d10, p2_c1) at t104 (stuck for its last use) + X^2 Z on cat.d7 at t116, gaps 101.9/58.4 dB.
- Rate: 2 failures in 3M samples of a set with pair odds 0.038 per attempt gives about 2.6e-8 per attempt for exactly
  two faults (90%: 7e-9 to 7e-8), times about 0.45 for the other faults of a real attempt, so about 1e-8 per attempt,
  about 1e-6 per SF0 row and about 3e-8 per kept output. R11Y's 5M held-out expected about 0.1 such failure.
- M2 (stuck copies in the earlier uses of each copy, 706 locations, 3M, seed 107404): 149 SF0 rows, 1 failure at
  gX 5 dB. Stuck copies that hit two or more uses almost never leave the catalyst silent. The exposure is the last
  use. Verdict: SF0 is not strictly safe under SI1000 (a two-fault class with confident F = 0), but its rate is about
  1e-8 per attempt, small against 1e-5 and 3e-6 and a few percent of 1e-6. A cap of the SF0 rows' score at about
  53 dB would keep them out of the 1e-6 row.

## M3 (Oct 17 21:05 PDT) RC design (Z-type real-time catalyst correction), first screens and census
- Private engine engine/protosim_r12 (one-line change: LUT3 corrections of RTDEC ids >= 900 logged in "rt" as
  3*qutrit + power); reproduces engine/protosim exactly on 3000 shots of s10qP2.
- Circuit s10qR (code/mkrc.py on s10qP2): RTDEC LUT3 (Z table, the 4 X-check records of the cycle, negated sign as PC)
  after the pass cycles t49, t72, t92, t116 (mode A, immediate) and t139 (mode U: REQ r139 + r116 = 0, it only undoes
  an error that the t116 correction wrote from a measurement error). Physical correction in the next tick (data idle,
  same noise in SD6 and SI1000), one tick of latency. No qudits added, noise lines unchanged. Zero mode clean.
- Forced on the zero-rate twin: Z on d4 at t60 is removed at t72 (F = 1); Z on d4 at t23 is removed at t49, half the
  draws carry the heralded Z on the column rows 0-2.
- Decoding (code/rcmodel.py, code/rcpatch.py): rows with an X-check deviation at a mode-A slot are RC rows. Their X-check
  pattern is explained by events: D (data Z error seen at slot s, one window), M (measurement error at s, RC writes a
  Z on the LUT's qutrit, removed at s+1, one window), Dm (D missed once by a measurement error, two windows), Dw (D whose
  value a measurement error shifted, two windows), MC (Z on a two-check qutrit between the two checks of a cycle: RC
  completes a Z logical, rejected) and I (isolated deviation without RC). Accepted when the best explanation has at most
  two windows, no MC weight above 1e-3, Z side TL2. Z-sector extras: the dephasing outcomes of the explanations times
  the 2-fault transient extras of the rest of the pattern. est_cat = posterior of a full-column (Z-bar) outcome.
  C never recovers an RC row. An RC correction of weight 2 aborts the attempt in real time (code/rcfilter.py).
- Screen, training seed 107001, 200k each, pass level (ideal final round): s10qP2 production 0.4209, Ymax 0.4543;
  s10qR production 0.4590 (RC rows 8.6% of attempts), Ymax 0.4924 (+0.038). Acceptance at gap cuts 40/50/60 dB:
  base 0.404/0.383/0.331 (0 failures), RC 0.433/0.395/0.339 (failures 2/1/1). First versions without Dm and the weight-2
  abort had 7 failures above 40 dB (a Z error missed once by a measurement error lives two windows; a mid-cycle error
  on a two-check qutrit makes RC complete Z_L, which a lambda readout error then hides).
- Single-fault census of s10qR at pass level (code/rccensus.sh): 122,376 production rows (11,678 RC rows) and 6,696 C
  rows, 0 failures. Single faults that make a weight-2 RC correction abort (768 at t49, 288 at each later cycle).
- Random pairs (strat k=2 over all locations, 300k, seed 107411), pass level, model without Mc: 3 Z failures at
  gaps <= 20 dB, none above 30 dB.
- Targeted pairs on catalyst data, catalyst ancillas and copies (3094 locations, 300k, seed 107412), model without
  Mc: 158 failures, 11 above 30 dB, 4 above 40 dB, 2 above 50 dB. The confident ones are a measurement error at an
  RC slot (RC writes Z on the LUT's qutrit) plus a Z-type fault on that qutrit or its one-check partner before the
  next slot that cancels it: only one deviation shows, it looks like D with the wrong window. Added the event Mc
  (rate p_meas x Z rate before the next interaction x 1/2, relative weight about 4e-3 against D). Re-decode running.
  The first re-decode of this record was killed by the memory limit (3.7 GB for 290k rows while another decode ran):
  large decodes now run one at a time.
- SF0 cap (code/mkhistF_cap.py, SF_CAP_DB): R11Y's SI1000 1e-3 held-out 5.0M with the SF0 rows' growth score capped
  at 53 dB: 0.4300 (k24) / 0.3906 (k6) / 0.3555 (k2) instead of 0.4300 / 0.3906 / 0.3661. The cap keeps the SF0 rows
  in the 1e-5 and 3e-6 rows and takes them out of the 1e-6 row, where the stuck-copy class is a few percent of the
  budget. Cultivation reaches no 1e-6 point, so the 1e-6 win stays.

## M4 (Oct 17 21:20 PDT) RC-A (correct every X-check deviation) rejected; X-type correction ruled out; RC-2 started
- Screen re-decoded with Mc (training 107001, pass level, gap cuts 30/40/50/60 dB): RC-A acceptance 0.4467/0.4323/
  0.3909/0.3357 with 2/2/1/1 failures, base s10qP2 0.4136/0.4041/0.3834/0.3306 with 0/0/0/0. Gain +2.8% at 40 dB,
  +0.8% at 50 dB, +0.5% at 60 dB: RC rows carry lower gaps.
- Targeted catalyst and copy pairs re-decoded with Mc: failures above 30/40/50 dB 6/3/0 (before 11/4/2), base 0.
  Crude rate of these two-fault classes in real attempts: 3 failures in 300k samples of a set with pair odds about
  1.0 per attempt, times about 0.45 for the rest of the attempt, about 5e-6 per attempt at 40-50 dB, close to the whole
  1e-5 budget at Y 0.43. The screen agrees (2 RC-row failures above 40 dB in 200k). Cause: RC turns a measurement
  error into a written Z error and a dephasing window, so a single further fault (a cancelling Z, a missed detection,
  a shifted value) gives a window the decoder does not know. RC-A is not adopted.
- X-type correction, posterior of an X-logical completion per corrected row (two X errors on the other qutrits of a
  weight-3 X logical in the same interval against one on the corrected qutrit, PIR rates): SI1000 1e-3 1.1e-2 to
  2.9e-2 (median 1.8e-2), SI1000 5e-4 0.6e-2 to 1.4e-2, SD6 5e-4 0.8e-2 to 1.9e-2. An X-corrected row can never
  enter a cut at P <= 1e-5, so the X-only and mixed early persistent errors stay rejected. Not built.
- RC-2: the RTDEC table corrects only the weight-1 two-check syndromes (Z on qutrits 3, 4, 5; luts/qsurf_3x3_Z_two.json),
  at all five pass slots. A single measurement error never triggers a correction, so the M, Mc and Dw classes are gone.
  Events: D (both checks at s), Dp (one check at s, both at s+1, corrected at s+1: a fault between the two checks'
  interactions, or a hidden detection, two windows), I. Circuit pir/s10qR2, zero mode clean. Screen running.
- RC-2 screen (training 107001, 200k, pass level): production 0.4403 (base 0.4209, +1.9%; RC rows 2.0% of attempts);
  acceptance at 30/40/50/60 dB 0.4314/0.4203/0.3970/0.3488 (base 0.4136/0.4041/0.3834/0.3306, so +1.6%, +1.4%, +1.8% at
  the tight cuts) with failures 3/1/1/1. Two RC-row failures above 40 dB (gZ 68.3 and 42.6), each two or three
  catalyst faults plus outer faults (a Z error during a cycle in the F frame, a mixed error whose X parts cancel in a
  Z check). More training chunks running (107002-107010) to measure the failure density at 40-60 dB.
- RC-2 targeted catalyst and copy pairs (300k, seed 107413), pass level: failures above 30/40/50 dB 2/0/0 (RC-A 6/3/0).
- RC-2 single-fault census, pass level: 117,402 production rows (4,368 RC rows) and 6,304 C rows, 0 failures.
- Built RC-2 for SI1000 5e-4 (pir/s10qR25) and SD6 5e-4 (pir/s8fR25, RC after t22, t34, t45, t58, t70); zero mode clean.

## M5 (Oct 17 21:25 PDT) RC-2 at 1e-3: clean in the two-fault tests, but RC rows fail far more often at real noise
- RC-2 random pairs (300k, seed 107414), pass level: 4 production failures, all below 10 dB; C rows 0 failures.
- RC-2 training screens 107001-107004 (800k), pass level, arm pass:C: Ymax 0.4733 (base PC design, R11Y's 5M held-out,
  0.4554), Y@1e-5 0.4295 (k4) against 0.4335 (k24), Y@3e-6 0.3221 (k0) against 0.4191 (k7). In 600k attempts the RC
  rows (12,004, 2.0%) had 3 failures above 40 dB (68.3, 54.9, 42.6 dB) and the other rows (about 265k) had 1: about
  2.5e-4 per RC row against about 4e-6 per other row. Each RC failure has two or three catalyst faults plus outer
  faults, so the two-fault tests cannot see them. At 1e-3 they add about 5e-6 per attempt, the size of the whole 1e-5
  budget at Y 0.43. RC-2 is not adopted at 1e-3.
- At 5e-4 three-fault classes should fall by about 8x while the RC rows fall by 2x. Held-out RC-2 at SI1000 5e-4 runs
  in two loops (seeds 108501-108510 and 108511-108520), growth into 11x11 with SF rows (code/rcloop.sh).
- Early persistent class recovered (SI1000 1e-3, unflagged production 0.4209 on training 107001): RC-A +3.8% of
  attempts (about 15% of the unflagged early persistent class, about 60% of its Z-only part), RC-2 +1.9% (about 7%).
  X-type: none at the targets (posterior 1-3% per corrected row).
- Task 3 (copy flags), budget per copy from the PIR (X-type error probability, SI1000 1e-3): CC gates 0.77%, fan-out
  CZ 0.53%, reset and readout flips 0.70%, resonator idles in MR ticks 0.53-0.93%, other idles 0.79-0.82%; total
  3.1-3.6% per copy (R11Y measured 4.1-4.8% per flag). A flag readout and reset per use adds a 5p readout flip and a
  2p reset flip per use, about 0.7% each time, more than the 0.13% per resonator tick it removes, so per-use flags
  raise the flag rate. Reading p0 and p2 copies right after their last use (t139 instead of t156) would remove about
  0.3% per copy, about 1% of flagged attempts, but those are innocent flags that SF0 already keeps. Not built.

## M6 (Oct 17 21:20 PDT) rescoring with the SF0 cap; SD6 5e-4 information only; laptop still unreachable
- SI1000 1e-3, R11Y's held-out 5.0M (104002-104029), SF0 rows capped at 53 dB (code/assemble1e3.py on
  data/histSF0cap53_P_1e3.json): 0.4300 (k24, P90 1.5e-5, V/out 4661) / 0.3906 (k6, P90 5.4e-6, V/out 5130) / 0.3555
  (k2, P90 3.0e-6, V/out 5637). Matched yield against cultivation d1 = 3: Y 0.411 P 3.77e-6 (k9 of 2.06M) against
  about 1.0e-5 (k44), p 0.012; Y 0.292 k0 of 1.46M (P90 1.6e-6) against about 3.0e-6 (k11), p 0.025. Against the
  s10q + flip1-X design (1.8M): Y 0.411 p 0.014, Y 0.42 p 9e-5. Restart-folded cultivation 0.483 / 0.342: we lose 1e-5
  there and win 3e-6 and 1e-6.
- SD6 5e-4, information only (R11Y's held-out 1.6M of PI + PC runs, PC-lite rule plus SF0 rows, data/histSF0cap*_PCL):
  uncapped 0.6811 (k13) / 0.6741 (k3) / 0.6732 (k1); SF0 capped at 45 dB the same; capped at 38 dB 0.6811 / 0.6556 /
  0.6548. Current s8f 0.6596 / 0.6561 / 0.6539, cultivation 0.7126 / 0.6752 / 0.6424. SF0 at SD6 carries the stuck-copy
  class (one F = 0 failure in 1.6M, about 6e-7 per attempt), so this is not a candidate under the check rules, and it
  would not reach 0.713 anyway.
- Laptop bridge still down at 21:19 PDT (one try).

## M7 (Oct 17 22:00 PDT) RC-2 at SI1000 5e-4, first 1.0M held-out (108501-108503, 108511-108512)
- RC-2 + SF0 (grow:ZM+C, per attempt, data/histSF0_R2_5.json): Ymax 0.7182, Y@1e-5 0.6991 (k10, P90 2.2e-5, V/out 3305),
  Y@3e-6 0.6936 (k2, P90 7.7e-6, V/out 3331), Y@1e-6 0.6730 (k0, P90 3.4e-6, V/out 3433). RC-2 alone 0.6865 / 0.6810 /
  0.6607. Current PC + SF0 (R11Y 1.2M) 0.6871 (k10) / 0.6824 (k2) / 0.6585 (k0); cultivation d1 = 3 0.6971 (k681) /
  0.6710 (k166) / 0.6373 (k88).
- Matched yield against the current design: Y 0.6871 1.46e-6 (k1 of 687k) vs 1.06e-5 (k11 of 825k), p 0.008;
  Y 0.6971 7.5e-6 (k7) vs 1.4e-5 (k14), p 0.19.
- RC rows at 5e-4 (1.2M incl. the unfinished chunk): 18,261 RC rows (1.5%), failures above 40 dB 1 RC (42.4 dB) and
  2 others (56.8, 41.5 dB) among 782k other rows: RC rows about 20x worse per row (60x at 1e-3), small against their
  yield at this p.
- More held-out chunks queued (to 108530).
- 22:35 PDT, 13 chunks (2.6M): RC-2 + SF0 0.6993 (k22, P90 1.6e-5) / 0.6935 (k6, P90 5.8e-6) / 0.6555 (k1, P90 2.3e-6),
  V/out 3.30k-3.53k; RC-2 alone 0.6867 / 0.6810 / 0.6438. Against current: Y 0.6871 p 0.001, Y 0.6971 p 0.06. RC rows
  39,814 (2.3% of production rows) hold 2 of the 4 failures above 55 dB (62.9, 55.0 dB) and 3 of 6 above 40 dB.

## M8 (Oct 18 00:10 PDT) SI1000 5e-4 RC-2 final held-out: 6.0M (108501-108530), grow:ZM+C, per attempt
- RC-2 + SF0 (data/histSF0_R2_5.json, data/score5_final.txt, data/score_histSF0_R2_5_full.json): Ymax 0.7180,
  Y@1e-5 0.6998 (k53, P90 1.5e-5, V/out 3302), Y@3e-6 0.6939 (k15, P90 5.1e-6, V/out 3330), Y@1e-6 0.6711 (k5, P90
  2.3e-6, V/out 3443). RC-2 alone 0.6871 (k52) / 0.6813 (k15) / 0.6530 (k4).
- Cultivation d1 = 3 SI1000: 0.6971 (k681) / 0.6710 (k166) / 0.6373 (k88), V/out 7.3k-8.0k. Matched yield (conditional
  binomial, ours lower): Y 0.6971 5.5e-6 (k29 of 4.18M) vs 1.0e-5 (k766 of 56M) p 5e-5; Y 0.6710 9.9e-7 (k5) vs 3.2e-6
  (k227) p 9e-4; Y 0.6373 2.0e-7 (k1) vs 1.0e-6 (k88) p 0.012. Restart-folded cultivation 0.7553 / 0.7270 / 0.6905: in
  that view we lose all three.
- Against the current PC + SF0 (R11Y 1.2M, 0.6871 / 0.6824 / 0.6585): Y 0.6871 2.1e-6 (k11 of 4.12M) vs 1.06e-5 (k11
  of 825k) p 3e-4; Y 0.6971 5.5e-6 (k29) vs 1.4e-5 (k14) p 0.008.
- The 1e-5 win needs SF0: without the flagged rows RC-2 gives 0.6871, below 0.6971.
- RC rows at 5e-4 (6.0M): 91,872 RC rows (2.2% of production rows) hold 6 of the 10 failures above 50 dB (86.0, 62.9,
  57.9, 55.0, 53.4, 51.0 dB) against 4 in 3.91M other rows: about 60x the per-row rate at high gaps. Sensitivity only
  (a cap chosen on held-out data is not a decision rule): RC rows capped at 45 dB give 0.6998 / 0.6939 / 0.6767 (k4),
  at 40 dB 0.6998 / 0.6796 / 0.6792.
- Growth-level checks of RC-2 (RC rows only, 11x11 without growth noise, code/rcgrowchk.sh): census 4,368 rows 0
  failures; random pairs 3,469 rows 4 failures at <= 7.1 dB; targeted catalyst and copy pairs 9,288 rows 30 failures,
  the highest at 27.1 dB. Clean above 30 dB.
- 00:06 PDT: held-out RC-2 at SI1000 1e-3 running (108001-108008, two loops), to document RC-2 there.

## M9 (Oct 18 00:50 PDT) R12R2 restart: state, guard screen on spent data, first SD6 runs
- Restart check: no process alive. h3R2 (RC-2 at SI1000 1e-3, task 3): 108001 complete (pass, growth, rcest, SF rows),
  108002 growth and rcest complete but its SF rows unfinished (added.json only), 108003 pass only. Nothing of h3R2 is
  used until rerun. All SI1000 5e-4 h5R2 data (108501-108530) finished before the restart.
- s8fR25 (M4) was built on the bare s8f PIR (no rx growth LUTs, no PC), so it is not the production family. Rebuilt
  RC-2 on R11Y's PI + PC circuit: pir/s8fP2IR2 (RC-2 at the pass cycles t22, t34, t45, t58, t70, ids 950-954). Zero
  mode clean (300 shots, fullmode).
- Preparation rules on PI runs (code/prepgate.py): PCL (PC-lite), PIG (PI with the Z guard: abort when a Z-check
  comparison between the two preparation cycles fires, dets 76, 78, 81, 83), PI (keep all). Screen on R11Y's spent
  1.6M (105501-105508, s8fP2I), per attempt, grow:ZM+C, SF0 capped at 53 dB (code/sd6score.sh):
  PCL 0.6628 / 0.6556 / 0.6548, + SF0 0.6811 (k13) / 0.6741 (k3) / 0.6732 (k1), Ymax 0.7131.
  PIG 0.6698 / 0.6625 / 0.6617, + SF0 0.6880 (k13) / 0.6810 (k3) / 0.6801 (k1), Ymax 0.7204.
  PI  0.6782 / 0.6708 / 0.6699, + SF0 0.6964 (k13) / 0.6892 (k3) / 0.6883 (k1), Ymax 0.7291.
  Prep-fired rows 5.2% of attempts: Z-check change involved 2.9% (Z alone 1.5%), X only 2.3% (PC pattern 0.64%).
  The cuts at SD6 5e-4 sit at 38-45 dB, so the 53 dB cap does not take SF0 rows out of any row here.
- The two targeted-pair PI failures (R11Y chkS/pt rows 22519, 34901, F = 0 at gZ 23.3 and 31.7 dB) both fire det 76
  (Z-check change of check r104 vs r48). The gauge fix (RTDEC id 0) reads the cycle-2 Z checks (r104, r106, r109,
  r111), so a cycle-2 readout error sets a wrong gauge: an X error on the catalyst through gate 1, and one more fault
  completes a logical. The guard aborts both rows.
- Running: SD6 stuck-copy search (code/mklocs_sc.py: copy locations from reset to last CC of each use plus catalyst
  data locations from the first CC to the next catalyst measurement, 574 locations, L_sel 0.287; strat k=2, 3M,
  seed 111001, out/sd6/SC1) and the RC-2 training screen (s8fP2IR2, 109001-109005, out/sd6/trR2).

## M10 (Oct 18 01:00 PDT) SD6 stuck-copy class measured: 1.7e-7 per attempt, not removed by the 53 dB cap at SD6
- Search (out/sd6/SC1, s8fP2I, 574 locations, L_sel 0.287, strat k=2, 3M, seed 111001): 3,566 SF0 rows, 57 failures,
  24 confident (>= 30 dB; 12 with F = 0, 12 with F = 0.25; 23 of them >= 53 dB before the cap). Pair odds 0.031, times
  about 0.7 for the rest of the attempt: 1.7e-7 per attempt (90%: 1.2e-7 to 2.4e-7), about 2.5e-7 per kept output.
  That is 2.5% of the 1e-5 budget, 8% of 3e-6 and 25% of 1e-6. SI1000 1e-3 had about 1e-8 (s10q copies serve five
  columns per reset, s8f copies one).
- Pairs found: copy reset X error before its use (QXERR) + X on a catalyst qutrit (6 of 24), CC-gate faults on a copy
  or column qubit (HDEP2) + X-type catalyst or copy faults (the rest). A column qubit that disagrees with its copies
  is the same class (copies flagged, one group of C-hat in the wrong branch).
- At SD6 5e-4 the 3e-6 and 1e-6 cuts sit at 38-45 dB, so the 53 dB cap leaves the SF0 rows in every row (the GOAL
  note that the cap keeps them out of the 1e-6 row holds only where that cut lies above 53 dB, as at SI1000 1e-3).
- Ymax to Y@1e-5 gap at SD6 5e-4 (PI + SF0, R11Y spent 1.6M): 0.033, of which 0.030 is C-recovered rows at 20-25 dB
  (47,545 rows, 18 failures, P 3.8e-4 per row). Their est_cat (median 6.5e-3, from C's X-logical posterior p_xl)
  overstates their infidelity about 22x (sum est 335 vs sum 1 - F 15), but even at the true rate they cannot enter a
  1e-5 cut. The 1e-5 row is set by about 11 confident failures (>= 35 dB) among the clean rows, the d = 3 catalyst
  floor, so it needs about 0.017 more clean yield.
- First RC-2 SD6 chunk (s8fP2IR2, 109001, 200k): RC rows 2.3% of production rows; Ymax PCL 0.7009, PIG 0.7101,
  PI 0.7211, + SF0 0.7196 / 0.7288 / 0.7398 (R11Y's s8fP2I: 0.7131 / 0.7204 / 0.7291 with SF0). RC-2 adds about 0.01.
- Running: census of s8fP2IR2 (code/sd6chk.sh single, out/sd6/cenR2), RC-2 screen 109003-109005.

## M11 (Oct 18 01:15 PDT) RC-2 on the SD6 PI + PC circuit: screen, census and random pairs; PIG0; RC-A built
- PIG0 (new rule in code/prepgate.py and code/sd6cls.py): PIG plus the Z-change-only rows whose later catalyst
  detectors are all silent. A mis-gauge shows in the pass cycle-1 Z checks, so keeping such a row needs a second fault
  that cancels the wrong gauge. On R11Y's spent 1.6M: PIG0 + SF0 0.6936 (k13) / - / 0.6856 (k1), between PIG and PI.
- Training screen s8fP2IR2 (109001-109004, 800k, per attempt, SF0 cap 53): PCL + SF0 0.6902 (k6) / - / 0.6800 (k1);
  PIG + SF0 0.6989 (k6) / - / 0.6884 (k1), Ymax 0.7289; PIG0 + SF0 0.7045 (k6) / 0.6990 (k2) / 0.6939 (k1), Ymax
  0.7345; PI + SF0 0.7097 (k6) / - / 0.6989 (k1), Ymax 0.7401. RC-2 adds about 0.01 at every rule.
- Census of s8fP2IR2 (code/sd6chk.sh single, out/sd6/cenR2): 63,270 production rows (3,204 RC rows, 3,732 prep-fired
  rows of every pattern), 6,924 C rows, 723 SF0 rows: 0 failures at pass level and after growth.
- Random pairs (strat k=2, 300k, seed 111011, out/sd6/prR2): 223,471 production rows (4,194 RC), 13,203 C rows, 5,407
  SF0 rows: 8 failures, the top ones C rows at 21.9 and 21.7 dB (F = 1/2), one RC row at 19.1 dB, none above 22 dB,
  no prep row and no SF0 row among them.
- C rows by est_cat on R8C3's spent s8f 3M: est 3-6e-3 19.8k rows 7 failures, 6-10e-3 67k rows 114 failures. No clean
  subgroup, so no C recalibration.
- RC-A for SD6 (pir/s8fP2IRA: full Z table, mode A at t22, t34, t45, t58, mode U at t70). Zero mode clean. At SI1000
  1e-3 RC-A failed on measurement errors at RC slots (5p readout flips); SD6 readout flips are p, so the class should
  be about 20x rarer here. Screen 109011-109014 and the RC-2 targeted pairs (300k, locsCC_s8f.txt = R8S's T PIR set,
  1052 locations, L 0.526) running.
- SD6 1e-3 circuits built with code/mks8f.py (build8 with R8C3's s8f knobs reproduces its 5e-4 PIR md5; rx, PI, PC,
  RC-2): pir/s8fP2I_0.001, pir/s8fP2IR2_0.001, zero mode clean. s10q with SD6 noise (code/mks10sd6.py): 88 ticks,
  pass slots t24, t36, t47, t60, t72, PC added (pir/s10qP2_SD6, zero mode clean). RC-2 cannot go after t24 and t60
  there without an extra tick (CC on catalyst qutrits 0, 2, 3 in the next tick).

## M12 (Oct 18 01:18 PDT) RC-2 targeted pairs at SD6: one RC failure at 46 dB; RC-A screen +0.014 Ymax
- RC-2 targeted copy-catalyst pairs (out/sd6/ptR2, 300k, seed 111012, locsCC_s8f): 25,172 production rows (7,203 RC),
  10,761 C rows, 2,733 SF0 rows. Failures >= 30 dB: PCL 3, PIG 3, PIG0 3, PI 6. Under PIG/PIG0: one RC row at 42.5 /
  46.1 dB with F = 0 (TDEP2 X^2 Z on cat.d3 with cat.bZ5 at t54, RC-2 removes the Z at t59, then TDEP2 X on cat.d6 and
  X on ancilla aZ5 at t68: the X parts and the hidden Z-check readout make a wrong logical class), and two non-RC rows
  at 35.7 / 36.2 dB (two Z errors on cat.d1 or d0 and d1 about 19 ticks apart: one X-check deviation that looks like a
  readout flip while the first Z lived through the CC layers). The two non-RC rows are the d = 3 floor of the base
  circuit (a two-fault alternative about p below the best, about 33-36 dB). Crude rates (pair odds 0.082, x0.7):
  RC class about 2e-7 per attempt (90% up to about 9e-7), non-RC 36 dB class about 4e-7. PI-only extra failures:
  50.2 dB (RC row with a Z prep change), 39.6 dB (ZX2), 33.8 dB (Z). SF0 rows: 8 failures, one at 107.4 dB (stuck copy).
- RC-A screen (pir/s8fP2IRA, 109011, 200k): production rows 139,285 (RC-2 134,862 on 109001), RC rows 9,853, weight-2
  RC aborts 0.7% of attempts. PIG0 + SF0: Ymax 0.7487, Y@1e-5 0.7167 (k1, 200k only). RC-A targeted pairs running.
- References merged (code/mergehist.py): data/sd6/ref_s8f_5e4_R8C3.json (4.0M, 0.6596 / 0.6561 / 0.6539) and
  data/sd6/ref_s8f_1e3_R8S.json (8.4M, 0.3991 (k38) / 0.3699 (k10) / 0.2915 (k2)).

## M13 (Oct 18 01:22 PDT) RC-A rejected at SD6 too; candidate fixed; SD6 5e-4 held-out started
- RC-A census (out/sd6/cenRA): 66,743 production rows (7,349 RC), 7,556 C rows, 721 SF0 rows, 0 failures.
- RC-A targeted pairs (out/sd6/ptRA, 300k, seed 111013): failures >= 30 dB under PIG0: 5, all RC rows (55.4, 50.6,
  47.0, 45.5, 33.4 dB; two catalyst faults with X and Z parts, RC removes the Z part, the X parts end in the wrong
  class). About 1e-6 per attempt above 30 dB (90% from about 3e-7), against about 2e-7 for RC-2's one RC failure. At
  the SD6 1e-6 cut (about 40-45 dB) that is the whole budget. RC-A is not adopted (screen 109011-109012, 400k: PIG0 +
  SF0 Ymax 0.7467, Y@1e-5 0.7143 (k3), so it would have been the only way to 1e-5).
- Candidate fixed before any held-out look: s8fP2IR2 (PI + PC + RC-2 circuit) with PIG0 + SF0 (cap 53). Checks: zero
  mode, census, random pairs clean above 22 dB; targeted pairs: the base circuit's two 36 dB two-fault failures and one
  RC-2 failure at 46 dB (about 2e-7 per attempt); stuck-copy class of SF0 1.7e-7 per attempt (M10). Secondary views on
  the same runs: without SF0, PIG, PCL.
- Held-out SD6 5e-4: two loops 110001-110015 and 110016-110030 (out/sd6/hoR2, SF rows in out/sd6/hoR2_hoF).
- PI failure cause (R11Y's targeted pairs replayed with logf=1, seed 7031, out/sd6/pirep): both failures start with a
  fault in the second preparation cycle that changes a Z-check value against cycle 1 (det 76). Row 22519: TXERR on
  ancilla cat.bZ0 at t8 flips its cycle-2 readout, the gauge fix (RTDEC id 0 reads the cycle-2 Z checks) writes a
  wrong X on the catalyst, and an X on cat.d0 at t30 (TDEP2 with cat.bX1) completes the wrong class (F = 0, 23 dB).
  Row 34901: TDEP1 X Z^2 on cat.d0 at t8; its X part shifts the cycle-2 Z check (det 76), its Z^2 part arrives after
  the cycle-2 X check, so PC does not act and the Z lives through gate 1; a Z^2 on cat.d1 at t29 makes the pair look
  like one readout flip (F = 0, 32 dB). The guard (abort on any Z-check change, PIG) removes both; PIG0 also removes
  them (22519 fires dets 90 and 152, 34901 fires det 91 after the preparation). With the guard a wrong gauge needs two
  faults in the preparation (as in CPREP), so PI-type preparation is safe at the two-fault level.
- Laptop bridge: not connected (one try at 01:22 PDT).

## M14 (Oct 18 01:36 PDT) fault budgets; RC-2 row density on training
- Fault budget per attempt (sum of location rates, SD6 5e-4): s8f family 5,761 locations, 2.88 in all, catalyst 0.449,
  copies 0.119. s10q built with SD6 noise: 6,754 locations, 3.38, catalyst 0.533 (+19%), copies 0.228 (+92%; its
  copies idle through more ticks because they serve five columns). Under SD6 the s10q schedule has no resonator saving
  to trade for this, so it should lose about 8% of Ymax to s8f before any decoder effect. A one-chunk screen follows.
- RC-2 rows on the SD6 5e-4 training screen (code/rcdens.py, 1M, PI production rows): RC rows 2.3%; >= 30 dB: RC rows 2
  failures in 14,930 (1.3e-4 per row), other rows 3 in 656k (4.6e-6); >= 50 dB: RC 1 in 12,906, other 0. Per row the
  RC rows are 30-50x worse at high scores, as at SI1000 5e-4 (60x); held-out will set the rate.
- SI1000 5e-4 board recomputed with cap 53 (data/histSF0c53_R2_5.json): 0.6998 (k53, P90 1.5e-5, V/out 3302) / 0.6939
  (k15, P90 5.1e-6, V/out 3330) / 0.6530 (k4, P90 2.0e-6, V/out 3538); no SF0 failure above 22.8 dB there, the cap
  moves SF0 rows out of the 1e-6 row because that cut lies above 53 dB at SI1000 5e-4.
- PIG0-only rows (Z-change rows with silent later catalyst) in the checks: census 748, random pairs 1,552, targeted pairs 632, no failure among them.

## M15 (Oct 18 01:55 PDT) queued after the 5e-4 held-out loops (code/afterA.sh, code/afterB.sh, waiting on PIDs 2232, 2238)
- SD6 1e-3 candidate: s8fP2I_0.001 (PI + PC, no RC) with PIG0 + SF0 (cap 53), the p-dependent variant as at SI1000
  (RC-2 only at 5e-4). Core A: census (out/sd6/cen1e3), targeted pairs 300k (out/sd6/pt1e3, seed 111022), stuck-copy
  search 3M (out/sd6/SC1e3, seed 111023), then held-out 110501-110508. Core B: held-out 110509-110516 (out/sd6/ho1e3),
  then the s10q-SD6 screen (111101, out/sd6/trS10) and an RC-2 SD6 1e-3 screen (109501-109503, out/sd6/trR2_1e3) to
  document RC-2 at 1e-3. Location sets at 1e-3 are the same ids (L_sel 1.052 targeted, 0.574 stuck-copy).

## M16 (Oct 18 02:35 PDT) SD6 5e-4 held-out 6.0M (110001-110030): win 3e-6 and 1e-6, lose 1e-5 by 0.008
- Adopted design PIG0 + PC + RC-2 + SF0 (cap 53) on s8fP2IR2, per attempt, grow:ZM+C (data/sd6/hist_hoR2_PIG0_SF0c53,
  board in data/sd6/board_hoR2_PIG0.txt): Ymax 0.7339, Y@1e-5 0.7049 (k54, P90 1.5e-5, V/out 3000), Y@3e-6 0.6987 (k14,
  P90 4.8e-6, V/out 3027), Y@1e-6 0.6896 (k5, P90 2.2e-6, V/out 3067). Restart-folded (PIG0 aborts 2.35%): 0.7219 /
  0.7155 / 0.7062. Without SF0: 0.6861 (k52) / 0.6795 (k13) / 0.6710 (k5). SF0 rows 113,758, top failure 28.3 dB
  (no stuck-copy failure in these 6M; about 1 expected).
- Cultivation d1 = 3 uniform: 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68), folded 0.7860 / 0.7448 / 0.7086.
  Matched yield (conditional binomial, H1 ours lower): Y 0.6424 1.9e-7 (k1 of 3.86M) vs 8.3e-7 (k68), p 0.048;
  Y 0.6752 8.0e-7 (k4 of 4.07M) vs 3.0e-6 (k206), p 0.0011; Y 0.6987 3.1e-6 (k15) vs 5.8e-6 (k398), p 0.0045;
  Y 0.7126 1.6e-5 (k85 of 4.28M) vs 1.1e-5 (k846), cultivation better (p 0.998 for ours lower).
- Against the current s8f (R8C3 4.0M): Y 0.6596 8.2e-7 (k4) vs 1.06e-5 (k36), p 6e-11; Y 0.6561 p 0.005; Y 0.6539
  p 0.057.
- RC rows (code/rcdens.py, all PI production rows): 91,365 (2.26%); failures >= 40 dB: RC 9 (1.0e-4 per row), other
  5 (1.3e-6 per row), about 80x per row; >= 50 dB 2 vs 2. RC rows carry most high-score failures, as at SI1000 5e-4.
- Secondary views, same runs: PIG + SF0 0.6994 (k53) / 0.6927 (k13) / 0.6841 (k5); PCL + SF0 0.6909 (k52) / 0.6853
  (k14) / 0.6784 (k5); PIG alone 0.6805 / 0.6740 / 0.6655; PCL alone 0.6721 / 0.6665 / 0.6572.
- SD6 1e-3 census of s8fP2I_0.001 (out/sd6/cen1e3): 60,066 production rows, 3,892 C rows, 721 SF0 rows, 0 failures.
- SD6 1e-3 targeted pairs (out/sd6/pt1e3, s8fP2I_0.001, 300k, seed 111022, pair odds 0.19): failures >= 30 dB: 3 under
  every rule (PCL = PIG = PIG0 = PI), none from a prep row: two at 52.2 dB (F = 1/2: a Z on cat.d8 or d7 at t49-50,
  then X Z on cat.d8 at t68; the Z lives through gate 2's layers and the later Z cancels it, so the X check shows one
  readout-like deviation) and one at 35.0 dB (HDEP2 on copy p0_c1 and cat.d8 at t15, HDEP2 p2_c1 / cat.d8 at t29).
  These are base-circuit classes (also in s8f). Rows kept only by PIG/PIG0: two X2-pattern failures at 29.5 dB
  (TDEP2 on cat.d0 / aZ0 in preparation cycle 1, then a Z on cat.d1 at t31-32), about 5e-7 per attempt.
  SF0 rows: 8 failures, one confident (95 dB, F = 1/4, stuck copy).

## M17 (Oct 18 02:55 PDT) alignment fix for RC-A rows; RC-A stays rejected; mixed guard does not save it
- Bug found and fixed: rcfilter.py marks weight-2 RC rows 'aborted' in the jsonl, and the decoders' row index (idx_ok,
  idx_rec) skips them, but prepgate.py, sd6cls.py and mixguard.py read jsonl lines by position. Only runs with
  weight-2 aborts are affected (RC-A: trRA, ptRA, cenRA). RC-2 and PI/PC runs have none (rcfilter {}), so every RC-2
  and SD6 held-out number above stands. All three scripts now skip aborted lines.
- Corrected RC-A screen (109011-109012, 400k, PIG0 + SF0): Ymax 0.7560, Y@1e-5 0.7236 (k3); without SF0 0.7371 /
  0.7048. (M12-M13 quoted 0.7487 / 0.7143 from the misaligned prep filter.)
- Corrected RC-A targeted pairs (ptRA): failures >= 30 dB under PIG0: 6 (RC rows at 55.4, 51.0, 50.6, 47.0, 45.5 dB and
  one non-RC at 34.1 dB is a Z-change row, aborted). Every RC failure >= 45 dB follows a correction on a one-check
  qutrit (7, 0, 7, 2, 6), four at the t58 slot, from mixed X/Z data errors, so RC-2 (two-check qutrits only) avoids them
  by construction and a confirmation step for one-check syndromes would not (they are data errors, not readout flips).
- Mixed guard (reject an RC row when a catalyst Z-check fires from the RC slot to the next pass cycle; code/mixguard.py,
  GUARD=mix in prepgate.py): catches 2 of the 5 RC-A failures >= 45 dB and misses RC-2's 46 dB one; removes 4% of RC-A
  RC rows in real noise. Not adopted. RC-A would reach 1e-5 at SD6 5e-4 (screen 0.7236) but carries about 1e-6 per
  attempt of confident failures, so it stays rejected.

## M18 (Oct 18 02:45 PDT) round 2: RC-A with a one-check cap, fixed before held-out
- Candidate (round 2, for the 1e-5 row): RC-A circuit (pir/s8fP2IRA) + PIG0 + SF0 (cap 53) + one-check RC cap: a
  production row whose RC corrections touch a one-check qutrit (0, 1, 2, 6, 7, 8) has its score capped at 33 dB
  (= -10 log10 p at 5e-4, the weight of the two-fault alternative). Reason: every RC-A targeted failure above 33 dB
  follows a one-check correction of a mixed X/Z data error whose X part the X decoder scores as independent. With
  the cap no targeted RC-A failure sits above 33 dB under PIG0 (the 34.1 and 33.4 dB rows have a Z prep change and
  abort). The cap does not move the 1e-5 cut (about 29 dB), so that row carries the class in full (about 1e-6 per
  attempt from the targeted rate, 14% of its budget); it keeps the class out of the 3e-6 and 1e-6 rows.
- Training (109011-109012, 400k, code/prepgate.py ONECAP_DB=33): capped rows 3.8% of attempts; Y@1e-5 0.7236 (k3),
  Y@3e-6 = Y@1e-6 0.6856 (k0, sample-limited). Uncapped the same 1e-5 row.
- SD6 1e-3 stuck-copy search (out/sd6/SC1e3, 3M, seed 111023): 3,563 SF0 rows, 16 confident failures (>= 30 dB; 15
  >= 53 dB before the cap, 9 with F = 0), pair odds 0.093, about 2.2e-7 per attempt (x0.45), 5.3e-7 per kept output.
- Queue: core B (code/afterB2.sh) RC-A random pairs (300k, seed 111014, out/sd6/prRA), s10q-SD6 screen, RC-A held-out
  110046-110060; core A (code/afterA2.sh) RC-A held-out 110031-110045 after the SD6 1e-3 held-out. The RC-2 1e-3
  screen is dropped from the queue (afterB.sh stopped by PID 3127 after its loop b started; loop b continues).
- Selection note: RC-2 (round 1) and RC-A + cap (round 2) both get held-out boards; the round-2 rule was fixed above
  before its held-out runs, and both boards are reported.

## M19 (Oct 18 03:15 PDT) RC-A random pairs clean of RC failures; round-2 candidate passes its checks
- RC-A random pairs (out/sd6/prRA, 300k, seed 111014): 229,772 production rows (13,550 RC), 14,430 C rows, 5,290 SF0
  rows; 16 failures: two C rows at 33.8 dB (pass level; C never recovers an RC row, so this is the base circuit's C
  class, which also fails at 30-40 dB on R11Y's s8fP2I data), RC rows at <= 13.4 dB, SF0 rows none.
- Round-2 candidate checks: zero mode clean; census clean (cenRA, 0 failures in 66,743 + 7,556 + 721 rows); random
  pairs no RC failure above 13.4 dB; targeted pairs no failure above 33 dB under PIG0 with the one-check cap (RC-2's
  two-check class, 46 dB in ptR2, stays possible); stuck-copy class as in M10. Held-out 110031-110060 next.

## M20 (Oct 18 03:30 PDT) SD6 1e-3 held-out 3.2M (110501-110516), s8fP2I_0.001 (PI + PC, no RC): the 1e-3 win holds
- Adopted rule PIG0 + SF0 (cap 53), per attempt, grow:ZM+C (data/sd6/board_ho1e3_PIG0.txt): Ymax 0.4811, Y@1e-5
  0.4356 (k15, P90 1.5e-5, V/out 4144), Y@3e-6 0.3499 (k3, P90 6.0e-6, V/out 5160), Y@1e-6 0.2881 (k1, P90 4.2e-6,
  V/out 6265); restart-folded 0.4562 / 0.3664 / 0.3018. Without SF0 0.4146 / 0.3499 / 0.2881. PIG + SF0 0.4294 (k14) /
  0.3805 (k3) / 0.3326 (k1); PCL + SF0 0.4209 (k13) / 0.3730 (k3) / 0.3257 (k1).
- Cultivation d1 = 3 (R9V): 0.395 / not reached (min P 3.18e-6 at Y 0.300) / not reached; at Y 0.35 ours 3.4e-6 (k4 of
  1.12M) vs 5.0e-6 (k18 of 2.38M), p 0.12. Current s8f (R8S 8.4M) 0.3991 (k38) / 0.3699 (k10) / 0.2915 (k2): at Y 0.3991
  4.9e-6 (k7) vs 1.0e-5 (k40), p 0.032; Y 0.42 7.6e-6 vs 5.7e-5, p 3e-22; Y 0.25-0.37 no difference (p 0.5-1).
- PIG0's lower 3e-6 and 1e-6 rows against PIG come from one F = 0 failure at 62.7 dB in a Z-change row with a silent
  catalyst (s110514 shot 127358, replayed with logf=1): its only catalyst fault is an X^2 on cat.d0 at t8 before the
  cycle-2 Z check (the gauge fix absorbs it); the failure comes from eight outer-code faults. Not a PIG0 mechanism.
- High-score failures at 1e-3 (>= 40 dB, code/hifails.py): 20 production rows, 17 of them without any prep detector
  (the base circuit's catalyst and outer classes, e.g. 87.3, 62.7, 56.0, 54.6 dB).
- s10q family with SD6 noise (pir/s10qP2_SD6: PC, info-only preparation, no RC; training 111101, 200k, flip1-X growth):
  copy flags 14.7% of attempts (s8f 8.8%), PIG0 + SF0 Ymax 0.6669 and Y@1e-5 0.6585 (k1), PI + SF0 0.6701 / 0.6616.
  The s8f family without RC gives Ymax 0.7259 (PIG0 + SF0) and 0.7291 (PI + SF0) on R11Y's 1.6M. The s10q schedule
  loses about 0.06 under SD6 (catalyst faults 0.533 vs 0.449, copy faults 0.228 vs 0.119 per attempt), and RC-2 cannot
  sit after its t24 and t60 cycles without an extra tick. Its information-only preparation behaves as PI on s8f
  (PI - PIG0 = 0.003 here). Not pursued.

## M21 (Oct 18 03:50 PDT) queue and housekeeping
- RC-A held-out 110031-110060 running on both cores (out/sd6/hoRA). After it, code/task3.sh finishes the SI1000 1e-3
  RC-2 held-out chunks (task 3): 108002 SF rows and 108003 growth were cut by the restart, so their partial outputs
  are deleted and recomputed; then 108004 and 108005 (out/h3R2, two loops).
- Disk: compressed the finished SD6 run records (jsonl -> jsonl.gz), 12 GB free.

## M22 (Oct 18 04:35 PDT) SD6 5e-4 beats cultivation d1 = 3 at all three targets (RC-A + one-check cap, held-out 6.0M)
- Design (round 2, rule fixed in M18): s8fP2IRA circuit (PI + PC + RC-A, weight-2 RC aborts in real time), PIG0, SF0
  (cap 53), RC rows with a one-check correction capped at 33 dB. Held-out 110031-110060 (6.0M), per attempt,
  grow:ZM+C (data/sd6/board_hoRAc33_PIG0.txt, hist_hoRAc33_PIG0_SF0c53.json): Ymax 0.7558; Y@1e-5 0.7231 (k56, P90
  1.5e-5, V/out 2962); Y@3e-6 0.6853 (k11, P90 4.0e-6, V/out 3125); Y@1e-6 0.6743 (k4, P90 2.0e-6, V/out 3176).
  Restart-folded 0.7390 / 0.7004 / 0.6892. Without SF0 0.7044 (k55) / 0.6665 (k9) / 0.6627 (k4). One SF0 failure at
  the 53 dB cap (the stuck-copy class), inside all three rows.
- Cultivation d1 = 3 uniform 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68). Matched yield (conditional binomial, H1 ours
  lower): Y 0.7126 4.9e-6 (k26 of 4.31M; the capped 33 dB bin is one tie group, so the cut holds Y 0.718) vs 1.08e-5
  (k846), p 5e-7; Y 0.6752 1.1e-6 (k5 of 4.05M) vs 3.0e-6 (k206), p 0.004; Y 0.6424 2.6e-7 (k1) vs 8.3e-7 (k68),
  p 0.048. Folded cultivation 0.7860 / 0.7448 / 0.7086: in that view we still lose all three.
- Against s8f (R8C3 4.0M): Y 0.6596 6.3e-7 (k3) vs 1.06e-5 (k36), p 8e-12; Y 0.6561 p 0.002; Y 0.6539 p 0.027.
  Against RC-2 + PIG0 + SF0 (round 1, 110001-110030): better at Y 0.7049 (4.9e-6 vs 9.8e-6, p 0.001), worse at
  Y 0.6853-0.6987 (p 0.96-1 for ours lower): the capped rows (3.8% of attempts, 17 failures, 8.6e-5 per row) leave
  the 3e-6 and 1e-6 rows, so RC-2 keeps more there (0.6987 / 0.6896), RC-A + cap more at 1e-5.
- The circuit variant depends on p and noise model: RC only at 5e-4 (SI1000 RC-2, SD6 RC-A with the one-check cap),
  none at 1e-3. Stop condition met for SD6 5e-4.

## M23 (Oct 18 05:05 PDT) task 3: RC-2 at SI1000 1e-3, held-out 108001-108004 (800k; 108005 still running)
- PC + RC-2 + SF0 (cap 53), per attempt, grow:ZM+C (code/assemble3.sh, data/histSF0cap53_R2_3.json): Ymax 0.4866,
  Y@1e-5 0.4236 (k3, P90 2.0e-5, V/out 4784), Y@3e-6 = Y@1e-6 0.3360 (k0, P90 8.6e-6; set by a failure above the cut).
  The adopted PC + SF0 (5.0M): 0.4300 (k24) / 0.3906 (k6) / 0.3555 (k2).
- Matched yield against PC + SF0 (H1 RC-2 lower): Y 0.411 8.4e-6 (k3 of 329k) vs 3.8e-6 (k9 of 2.06M), p 0.93;
  Y 0.3906 8.7e-6 vs 2.7e-6, p 0.97; Y 0.35 3.6e-6 vs 1.0e-6, p 0.95. RC-2 is worse at every matched yield here.
- RC rows (code/rcdens.py): 16,214 of 353,582 production rows (4.6%); failures >= 30 dB: RC 7 (4.8e-4 per row), other
  12 (3.6e-5 per row). The RC rows add about 9e-6 per attempt above 30 dB, the size of the whole 1e-5 budget at Y 0.42.
  This is why RC-2 is used only at 5e-4 under SI1000.
- Final task 3 with 108005 (1.0M, 108001-108005): PC + RC-2 + SF0 (cap 53) 0.4426 (k4, P90 1.8e-5, V/out 4580) /
  0.3671 (k1, P90 1.1e-5, V/out 5521) / 0.3362 (k0, P90 6.9e-6, V/out 6029); PC + SF0 (5.0M) 0.4300 (k24) / 0.3906
  (k6) / 0.3555 (k2). Matched yield (H1 RC-2 lower): Y 0.411 6.7e-6 (k3) vs 3.8e-6 (k9), p 0.88; Y 0.3906 7.0e-6 vs
  2.7e-6, p 0.95; Y 0.35 2.9e-6 vs 1.0e-6, p 0.93. RC rows 4.4% of production, failures >= 30 dB 9 (4.9e-4 per row)
  vs 17 in other rows (4.1e-5 per row). The higher 1e-5 point (k4 in 1M) comes from Ymax 0.487; at equal yield RC-2
  fails 2-3x more often, and its 3e-6 and 1e-6 rows are lower. RC-2 stays off at SI1000 1e-3.

## M24 (Oct 18 05:25 PDT) end of R12R2: no process left running; final boards (SF0 cap 53 everywhere)
- SI1000 1e-3, s10qP2 PC + SF0 (no RC), R11Y held-out 5.0M: 0.4300 (k24, P90 1.5e-5) / 0.3906 (k6, 5.4e-6) / 0.3555
  (k2, 3.0e-6), V/out 4661 / 5130 / 5637. Cultivation 0.411 (k44) / 0.292 (k11) / none.
- SI1000 5e-4, s10qR25 PC + RC-2 + SF0, 6.0M: 0.6998 (k53, 1.5e-5) / 0.6939 (k15, 5.1e-6) / 0.6530 (k4, 2.0e-6),
  V/out 3302 / 3330 / 3538. Cultivation 0.6971 (k681) / 0.6710 (k166) / 0.6373 (k88).
- SD6 1e-3, s8fP2I_0.001 PIG0 + PC + SF0 (no RC), 3.2M: 0.4356 (k15, 1.5e-5) / 0.3499 (k3, 6.0e-6) / 0.2881 (k1,
  4.2e-6), V/out 4144 / 5160 / 6265. Cultivation 0.395 / none / none.
- SD6 5e-4, s8fP2IRA RC-A + one-check cap 33 dB + PIG0 + PC + SF0, 6.0M: 0.7231 (k56, 1.5e-5) / 0.6853 (k11, 4.0e-6) /
  0.6743 (k4, 2.0e-6), V/out 2962 / 3125 / 3176. Cultivation 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68).
- Qudits 128 in the pass, 241 or 266 end to end (cultivation 453 or 461). RC only at 5e-4.
