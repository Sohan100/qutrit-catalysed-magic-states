# R11Y_yield NOTES (yield recovery: soft copy flags, catalyst rule, combined acceptance score)

## M0 (Oct 17 12:45 PDT) start
- Read GOAL.md (R9V rules, Oct 17 sections), R10A2 REPORT and NOTES, R8C3 NOTES, R8S and R7D reports, protosim spec, core/ir.py.
- Pipeline of s10q (R10A2): rt_outer.py (rx PIR) -> engine direct abort=1 -> t60t (tl2s production acceptance, LiftGap2
  gaps) -> stage pass (C recovery, C_catrule candidate.py via R7D c7) -> stage growth (flip1-X) -> hist10 -> score10.
- From R10A2's held-out chunk 101101 logs: engine aborts 21.2% (all at t156, the 6 copy flags CPF, the only PS
  detectors). Rows 157.7k: production ok 82.4k (41.2%), C candidates 17.6k, skipped as early persistent 52.6k (26.3%),
  recovered 6.4k (3.2%). So the catalyst rule removes 34.4% net, and most of it is the early-persistent class
  (a catalyst data error present through gate 2's layers measures Zbar, F = 1/2).
- Plan: (1) diagnose rejection classes on existing records and on one abort=0 engine run (training seed 103001);
  (2) soft copy flags; (3) graded catalyst rule; (4) combined score. Folder layout: code/ pir/ out/ ana/ data/ fail/.

## M1 (Oct 17 12:50 PDT) what rejects attempts (s10q, SI1000 1e-3, global rule, training seed 103001, engine abort=0)
- The engine draws per shot: an abort=0 run reproduces every unflagged row of the abort=1 run with the same seed
  (checked on 2309 rows of 101101; split counts equal R10A2's engine counts). So flagged rows can be added to any
  existing chunk without touching its unflagged rows.
- Per attempt (200k): copy flags fire in 21.1% (each of the 6 flags 4.1-4.8%; the reused copies live from t12 to t156
  and idle through every MR tick). Catalyst rule on all rows: early persistent 40.0% (26.1% unflagged, 13.9%
  flagged), C candidates 13.5%, syn0 with raw lambda != 1 3.3%, production ok 43.6% (41.4% unflagged, 2.2% flagged).
- Flagged rows mostly carry catalyst damage (a stuck copy puts C-hat on its group): only 10% of them pass the
  production rule (2.18% of attempts), 6% have every catalyst detector silent (1.26%).
- Early persistent errors start at the first pass cycle (t49, includes the preparation) about twice as often as at
  each later cycle (t72, t92, t116). They are fatal without a correction before gate 2 (a data error that persists
  through all layers of a gate measures Zbar). Only a real-time catalyst correction could recover this 40%.
- Candidates: SF1 (flagged rows accepted under the production rule, flag bits cleared for the decoders, no C) and
  SF0 (the subset with a silent catalyst). Screen on R10A2's spent held-out seeds 101101-101108 (abort=0 reruns, only
  the flagged rows are new). Held-out decision chunks 104001-104008 run the current design with the flagged rows
  kept aside (code/qrun11.sh), so any soft-flag rule can be added to them later.

## M2 (Oct 17 13:15 PDT) soft-flag screen started, preparation correction PC found
- Soft-flag screen (scrF, R10A2's spent seeds 101101-101108, flagged rows only): SF1 adds 4339 rows per 200k (2.17%),
  SF0 2534 (1.27%). Growth failures of the added rows of 101101 all sit at gaps <= 11.5 dB.
- Combined score: summed probabilities (sigma(gX) + sigma(gZM) + est_cat) instead of the min gap gives 0.4012 / 0.3443 /
  0.2371 on R10A2's 1.6M (min gap: 0.4016 / 0.3456 / 0.2290). No gain. The confident failures have both gaps high.
- Preparation correction PC (circuit change, no qudits, noise unchanged): an RTDEC LUT3 at t23 corrects a Z-type
  catalyst error when both preparation cycles show the same X-check syndrome (REQ: cycle 2 - cycle 1 = 0), merged
  physically into the t25 TZ/TZI tick. The X-check records carry the opposite sign of the LUT convention (SYN uses
  L1 2 r105 ...; the + sign did nothing). Zero mode clean. On training 103001 (abort=0, same seed as the base run):
  unflagged production 0.4143 -> 0.4227 (+0.84% of attempts), early persistent 0.2613 -> 0.2495; rows with a
  persistent preparation Z error: early 0.966 -> 0.281, production 0.004 -> 0.566. A miscorrection can only make
  Zhat_L, which lambda catches.
- Mis-gauged Z checks (a measurement error in preparation cycle 2) look like ~6% of attempts (Z-check change between
  the preparation cycles, 70% early persistent). No cheap fix (a third preparation cycle costs an MR tick).
- SD6 s8f 5e-4 (training 105001, abort=0): CPREP aborts 5.7%, flags 8.4% (production-ok among them 2.04%),
  early persistent 14.2% of attempts (unflagged). Soft flags alone cannot close the 0.053 gap at 1e-5; an
  info-only preparation (as s10q's cat_prep_info) plus PC plus soft flags might.

## M3 (Oct 17 13:20 PDT) soft flags screened and checked, PC needs full runs, held-out plan
- Soft-flag screen on R10A2's spent 1.6M (101101-101108), growth arm grow:ZM+C, per attempt (base = R10A2's numbers,
  reproduced exactly by ana/comb1.py): base 0.4016 (k7) / 0.3456 (k2) / 0.2290 (k0), Ymax 0.4439.
  SF0 (flagged rows kept only with every catalyst detector silent): 0.4134 (k7) / 0.3559 (k2) / 0.2363 (k0), Ymax 0.4566.
  SF1 (flagged rows under the production rule): 0.4214 (k7) / 0.3622 (k2) / 0.2397 (k0), Ymax 0.4656.
  The added rows bring no failure above 37 dB (top added failures 37.1, 36.7, 35.5 dB).
- Checks of the soft flags (code/flagproc.sh, out/chk): SF0 rows clean in the single-fault census (777 rows), random
  pairs (685 of 60k, seed 7211) and targeted copy-catalyst pairs (315 of 60k, seed 7011). SF1's extra rows (flag
  fired, catalyst deviating) fail in all three: census 1 of 74 (HDEP2 after CC p1_c2 -> cat.d7 at t98, a stuck copy:
  F = 0 at gZ 13.4 dB), random pairs 1 (10.8 dB), targeted 1 (16.4 dB). Adopted SF0, rejected SF1.
- PC adds an RTDEC, and that changes the engine's per-shot draws (most rows differ from the base run on the same
  seed), so PC cannot be scored as a delta on existing chunks. Held-out runs of the candidate s10qP2 (PC) + SF0 now
  (code/qrun11P.sh, loops loopP1 odd seeds 104003+, loopP2 even seeds 104002+). 104001 ran the current design
  (s10qc_g11, kept as a fresh reference; its flagged rows under SF0 in out/hoF_cur).
- A single-cycle correction at preparation cycle 2 on top of PC (s10qP3) adds only 0.10% production (measurement
  errors there become fatal). Not adopted.

## M4 (Oct 17 13:25 PDT) PC + SF0 checks clean; runs under way
- PC + SF0 checks at SI1000 1e-3 (out/chkP, only the rows where PC acted and the kept flagged rows are new; every
  other row has the base design's acceptance and physics, covered by R10A2's checks):
  census 1464 PC rows + 775 SF0 rows, 0 failures (pass and growth ZM); random pairs (60k, seed 7221) 375 + 3 recovered
  PC rows + 616 SF0 rows, 0 failures; targeted copy-catalyst pairs (60k, seed 7021) 884 + 183 recovered PC rows +
  330 SF0 rows, 0 failures. Zero mode clean.
- 104001 (current design, fresh held-out, 200k): Ymax 0.4438, +SF0 0.4564 (2525 rows added, one failure at 8.5 dB).
- SD6 s8f 5e-4 (training 105001, pass level): information-only preparation (PI, CPREP -> CPI) raises unflagged
  production 0.6389 -> 0.6524, PC (negated sign, as SI1000) to 0.6595, flagged production-ok 2.1%. Candidate for SD6:
  PI + PC + SF0 (pir/s8fP2I). Its checks run in slot B (code/checksS.sh) after its held-out chunks.
- SD6 s8f 5e-4 confident failures (R8C3's 15 cloud chunks): the top ones are Z-sector pass failures at 20-41 dB that
  the ideal-round decoder shares; X-sector growth-only failures sit at 17-25 dB. flip1-X would not move the 1e-5 cut.
- Slots: A = loopP1 (1e-3 PC, odd seeds 104003+), B = 104002 then SD6 5e-4 (105501-105508), SD6 checks, SI1000 5e-4
  (106501-106506), SF0 rows of all runs (code/slotB.sh).

## M5 (Oct 17 13:40 PDT) C with one residual deviation rejected; first PC chunk
- C recovery with MAX_RESID=1 (a late persistent catalyst error plus one isolated deviation elsewhere; production C uses
  0), screened on R10A2's spent 101101-101102 (code/ctest.sh, ana/scoreC.py): +2859 recovered rows per 200k (+1.4% of
  attempts) but two of them are confident F = 1/2 failures at 53.2 dB (est_cat 4.7e-6) and 45.7 dB (est_cat 2.7e-5),
  the fatal class the posterior underrates once a residual is allowed. Y@1e-5 0.4148 -> 0.4085, Y@3e-6 0.4019 ->
  0.3667 on these 400k. Rejected.
- First PC held-out chunk 104002 (no soft flags yet): production 84283 + recovered 6570, Ymax 0.4543 (current design
  0.444); Y@1e-5 0.4027 (k1, 200k only).

## M6 (Oct 17 13:58 PDT) three-cycle preparation rejected; 5e-4 SI1000 rejection classes
- s10q3M (code/mkg11.py: s10q knobs + prep_rounds 3 + cat_prep_cycles 3, build10 reproduces s10qc's PIR md5; gauge fix
  and PC by the mode of three cycles, M3 expressions): 179 ticks (+11), 16226 locations (+8.4%). Training 103001
  (abort=0): unflagged production 0.4141 (PC alone 0.4227), flags 22.6% (21.1%), early persistent 0.2457 (0.2495).
  The extra round costs what the majority saves. Rejected.
- SI1000 5e-4 (PC design, training 106001, abort=0): flags fire in 11.2% of attempts (production-ok 1.74%, silent
  1.27%), unflagged production 65.4%, early persistent 15.5% (+6.5% flagged), C candidates 6.1%.
- SD6 5e-4 candidate (PI + PC, flagged rows aside), first 3 held-out chunks (600k): Ymax 0.7107, Y@1e-5 0.6782 (k5),
  3e-6 0.6709 (k1), 1e-6 0.6704 (k0), V/out 3.1k, before the SF0 rows. Current s8f (R8C3, 4M): 0.6596 / 0.6561 /
  0.6539, Ymax 0.6885.

## M7 (Oct 17 14:25 PDT) SD6 5e-4: candidates fail their checks; SFp checks
- Held-out SD6 5e-4 (105501-105508, 1.6M, per attempt, grow:ZM+C), cultivation d1 = 3 uniform 0.7126 (k633) /
  0.6752 (k206) / 0.6424 (k68):
  PI + PC: Ymax 0.7099, 0.6782 (k13) / 0.6708 (k3) / 0.6699 (k1), V/out 3.1k.
  PI + PC + SF0: Ymax 0.7291, 0.6964 (k13) / 0.6892 (k3) / 0.6883 (k1, P90 3.5e-6), V/out 3.0k.
  PC-lite (prep-fired rows kept only for the PC pattern, flags hard; code/pclite.py on the same runs): f_cprep 4.5%,
  Ymax 0.6939, 0.6628 (k13) / 0.6556 (k3) / 0.6548 (k1). Current s8f (R8C3, 4M): 0.6596 (k34) / 0.6561 (k12) / 0.6539 (k4).
- SD6 checks (out/chkS): census clean (2496 prep-fired rows, 721 SF0 rows). Random pairs: one SF0 failure at 11.3 dB.
  Targeted copy-catalyst pairs: two failures among the PI rows at 23.3 and 31.7 dB (F = 0), both with a Z-check change
  between the preparation cycles (det 76, a mis-gauge) plus one more fault; the 1e-5 cut sits at 25-30 dB, so PI fails.
  Under PC-lite those rows abort, and the PC-pattern rows had no failure in census or pairs.
- Held-out SF0 at SD6: one confident failure at 107.4 dB (F = 0, nf 2: copy p0_c1 flag at t43 in layer 7 of gate 1 and
  the X check o_x22 at t47, final Z on the column qubit o_d45). The census and pairs did not reproduce it. SF0 is
  rejected at SD6.
- SFp (flagged rows with silent pass/final catalyst detectors, preparation detectors may fire): its extra rows are
  clean in the SI1000 PC checks (random pairs 19, targeted 387) and SD6 checks (11, 408). The census holds none.
- SD6 SF0 failure search (fail/sd6sf0): a noiseless twin with forced pairs (forcemulti) of the 6 single faults that fire
  only flag 206 and the 70 that fire only o_x22 (det 262), 6 outcome draws each: no pair reproduces the failure (all
  {206, 262} outcomes have strict F = 1). The mechanism stays open; SF0 stays rejected at SD6.

## M8 (Oct 17 15:25 PDT) SI1000 5e-4 held-out (106501-106506, 1.2M), per attempt, grow:ZM+C
- PC: Ymax 0.6941, 0.6744 (k10) / 0.6698 (k2) / 0.6464 (k0).
- PC + SF0: Ymax 0.7068, 0.6871 (k10, P90 1.9e-5, V/out 3343) / 0.6824 (k2, P90 6.5e-6, V/out 3366) / 0.6585 (k0, P90
  2.9e-6, V/out 3488). PC + SFp: 0.6880 / 0.6833 / 0.6594. SF0 rows 15267, 3 failures, top 8.4 dB.
- Current s10q (R8C3, 2.6M): 0.6651 (k21) / 0.6628 (k6) / 0.6388 (k1). Cultivation SI1000 d1 = 3: 0.6971 (k681) /
  0.6710 (k166) / 0.6373 (k88), V/out 7.3k-8.0k, folded 0.7553 / 0.7270 / 0.6905.
- Verdict at 5e-4 SI1000: lose 1e-5 by 0.010, win 3e-6 by 0.011 and 1e-6 by 0.021 (central values). At Y 0.6710 ours
  1.24e-6 (k1 of 805k) vs cultivation 3.18e-6 (k227 of 53.9M), conditional binomial p 0.15.

## M9 (Oct 17 15:35 PDT) larger SI1000 pair tests clean; 1e-3 held-out with 6 chunks
- PC + SF0 at SI1000 1e-3 (out/chkBig): random pairs 600k (seed 7241): 6833 SF0 rows, 3897 + 59 recovered PC rows, 0
  failures; targeted copy-catalyst pairs 300k (seed 7041): 1655 SF0 rows, 4396 + 909 recovered PC rows, 0 failures.
- Full PC census at pass level (out/chkP/cenfull): production 0 of 113,034, C 0 of 6,696.
- 1e-3 held-out, 104002-104011 (6 chunks, 1.2M): PC + SF0 Ymax 0.4678, 0.4364 (k6, P90 2.0e-5, V/out 4590) / 0.3660
  (k1, P90 8.9e-6, V/out 5473) / 0.3577 (k0, P90 5.4e-6, V/out 5601). PC alone 0.4239 / 0.3553 / 0.3472. SF0 rows
  15663, 22 failures, top 25.8 dB. More chunks running (loopP1b, loopP1c, loopP2b).

## M10 (Oct 17 18:00 PDT) SI1000 1e-3 held-out, 18 chunks (104002-104019 and 104021, 104023; 3.6M), grow:ZM+C
- PC + SF0: Ymax 0.4682, Y@1e-5 0.4326 (k17, P90 1.5e-5, V/out 4632, cut 39.0 dB), Y@3e-6 0.4129 (k5, P90 6.2e-6,
  V/out 4853, cut 45.6 dB), Y@1e-6 0.3662 (k1, P90 3.0e-6, V/out 5472, cut 55.4 dB).
  PC + SFp: 0.4344 / 0.4146 / 0.3677. PC alone: 0.4204 / 0.4011 / 0.3556. pass:C (ideal round): 0.4469 / 0.4330 / 0.4072.
  SF0 rows 46377, 69 failures, the highest at 30.0 dB (below every cut).
- Current design (R10A2 1.6M + 104001, 1.8M): 0.4016 (k8) / 0.3456 (k2) / 0.2290 (k0). Matched yield, candidate vs
  current: Y 0.411 2.70e-6 (k5 of 1.48M) vs 1.18e-5 (k10 of 740k), p 0.0085; Y 0.42 3.8e-6 (k7) vs 2.2e-5 (k19),
  p 4e-5; Y 0.35 k0 of 1.26M vs 4.0e-6 (k3 of 630k), p 0.037.
- Cultivation SI1000 d1 = 3 (0.411 k44 / 0.292 k11 / none): matched yield 0.411 ours 2.7e-6 vs ~1.0e-5 (k44, n
  derived as k/P), p 0.008; 0.292 ours k0 of 1.05M (P90 2.2e-6) vs ~3.0e-6 (k11), p 0.06. Restart-folded:
  cultivation 0.483 at 1e-5 and ~0.342 at 3e-6 (f_inj 0.147), ours unchanged (no early aborts): we lose the folded
  1e-5 point, win 3e-6 and 1e-6.

## M11 (Oct 17 18:15 PDT) final SI1000 1e-3 held-out: 19 chunks (104002-104017, 104019, 104021, 104023; 3.8M)
- PC + SF0 (grow:ZM+C, per attempt, data/histSF0_P_1e3.json, data/score_1e3.txt): Ymax 0.4682, Y@1e-5 0.4323 (k18,
  P90 1.5e-5, V/out 4635), Y@3e-6 0.3915 (k5, P90 6.2e-6, V/out 5119), Y@1e-6 0.3661 (k1, P90 2.8e-6, V/out 5473).
  PC alone 0.4201 / 0.3803 / 0.3555. SF0 rows 48848, 75 failures, highest 30.0 dB (cuts at 39.1 / 51.1 / 55.4 dB).
- vs current (1.8M): Y 0.411 3.0e-6 (k6 of 1.56M) vs 1.18e-5 (k10 of 740k), p 0.012; Y 0.42 p 5e-5; Y 0.35 p 0.033.
- vs cultivation d1 = 3 SI1000 (0.411 / 0.292 / none): Y 0.411 3.0e-6 vs ~1.0e-5 (k44), p 0.012; Y 0.292 k0 of 1.11M
  (P90 2.1e-6) vs ~3.0e-6 (k11), p 0.055 (cultivation counts derived as k / P). Beats cultivation at all three targets
  (central values; 1e-6 not confirmed at 90%). The 19th chunk moved Y@3e-6 from 0.4129 to 0.3915 (one failure near Y 0.40).

## M12 (Oct 17 19:25 PDT) final SI1000 1e-3 held-out: 25 chunks (104002-104025 without 104024, plus 104027, 104029; 5.0M)
- PC + SF0 (data/histSF0_P_1e3.json, data/score_1e3.txt): Ymax 0.4682, Y@1e-5 0.4300 (k24, P90 1.5e-5, V/out 4661,
  cut 40.0 dB), Y@3e-6 0.3906 (k6, P90 5.4e-6, V/out 5130, cut 51.3 dB), Y@1e-6 0.3661 (k2, P90 2.9e-6, V/out 5474,
  cut 55.4 dB). PC alone 0.4178 / 0.3795 / 0.3555. PC + SFp 0.4313 / 0.3922 / 0.3676. pass:C 0.4462 / 0.4314 / 0.3960.
- SF0 rows 64277, 102 failures; one above the 1e-5 cut, 42.5 dB (104025, F = 1/4, pass gap 4.3 dB): the known class
  where the growth decoder lifts a pass near tie, not a flag-specific mechanism.
- Matched yield vs current (1.8M): Y 0.411 3.8e-6 (k9 of 2.06M) vs 1.18e-5 (k10 of 740k), p 0.014; Y 0.42 5.5e-6 vs
  2.2e-5, p 9e-5; Y 0.35 k0 of 1.75M vs 4.0e-6 (k3), p 0.019.
- Matched yield vs cultivation SI1000 d1 = 3: Y 0.411 3.8e-6 vs ~1.0e-5 (k44), p 0.012; Y 0.292 k0 of 1.46M (P90
  1.6e-6) vs ~3.0e-6 (k11), p 0.025 (cultivation n derived as k / P).
- Verdict: at SI1000 1e-3 PC + SF0 beats cultivation d1 = 3 at all three targets (0.430 vs 0.411, 0.391 vs 0.292,
  0.366 vs none; the 1e-6 point is not confirmed at 90%). At 5e-4 it wins 3e-6 and 1e-6 under SI1000 and loses 1e-5
  by 0.010. SD6: no change passed its checks (PC-lite +0.003, not significant). Stop: the second round of candidates
  (C residual, three-cycle preparation, SFp, SD6 PI and SF0) brought no significant gain.
- No R11Y process is left running. Laptop unreachable at 13:58 PDT (not retried).
- Matched yield vs current at 5e-4: SI1000 PC + SF0 vs s10q (R8C3, 2.6M) at Y 0.6651 1.25e-6 (k1 of 798k) vs 9.1e-6
  (k20 of 1.73M), p 0.004; at Y 0.68 2.5e-6 vs 2.2e-5, p 5e-6. SD6 PC-lite vs s8f (4M) at Y 0.6596 6.4e-6 (k9) vs
  1.06e-5 (k36), p 0.13 (not significant). data/final_scoreboard.json collects the rows.
