# R10A2_si1000g NOTES (laptop copy; resumes R10A_si1000g)

## M0 (Oct 17 05:50 PDT) state recovered
- R10A built s10a, s10b, s10q (build10.py + catalyst10.py, resonator=global). Knobs on top of s7f: cat_sync, prep_sync
  A or B, final_merge, s10q also cat_prep_info + cat_prep_soft (no CPREP aborts). Cloud build10 reproduces the laptop
  s10q PIR exactly. s7fm (build8, module) matches R8S's s7f PIR, so s7fg (build8, global) is the faithful global twin.
- s10q held out (seeds 101001-101005, 1M attempts, g11, per attempt): grow:ZM+C Ymax 0.444, Y@1e-5 0.352 (k4, V/out
  5.6k), Y@3e-6 0.189 (k0), Y@1e-6 0.189. pass:C 0.423 (k4) / 0.382 (k1) / 0.365 (k0).
- Tick profile (code/mrprof.py): s7fg 24 measurement/reset ticks, 1063 resonator-idle locations (od 756, cd 132, cp 63,
  ca 36, cb 40, ox 18, oz 18). s10q 17 ticks, 780 (od 661, cd 84, cp 33, ca 2). s7fm (module rule) 763.

## M1 (Oct 17 06:55 PDT) where the s10q end-to-end loss comes from
- Worker stopped since 05:59 PDT, no R10A jobs queued. Seeds 101001-101005 are now SEEN (diagnosis only).
- pass:C (ideal final round) already beats cultivation d1 = 3 at all three targets. The growth arm loses: the loss is
  in the growth stage. Growth failures: grow-only X failures at 31-68 dB (R8G class G), Z failures where the pass
  decoder was unsure at 41-76 dB (R8G J tail). R8G's pass-est cut uses the ideal final round, not adoptable.
- Standalone growth 7x7 -> 11x11 (off2d, 5 rounds, perfect patch): distance 7 both sectors, raw failure 2.7e-5 (X),
  3.9e-5 (Z) per shot.

## M2 (Oct 17 06:55 PDT) growth diagnosis and the p1 test
- Standalone growth (perfect patch), complementary gap, 1M shots per sector: X 0 failures at gap >= 40 dB, Z 0 at
  >= 30 dB. The confident growth-arm failures need the pass's end: after the last noisy outer round (t139) the outer
  data idle 17 ticks (col 6 CC layer, last catalyst cycle, flags, final TMX at t156 with 2p on all 49 data), about one
  round of noise without a syndrome, right before the growth seam.
- Only PS detectors of s10q: the 6 copy flags at t156. Engine aborts 21.2% of attempts are all flags.
- Candidate p1: one noisy 7x7 round alone before the growth (GrowthV pre_rounds=1, distance 7, +97 qubit-rounds per
  growth), pass PIR unchanged. Code in code/stack10, hist10.py, mkjobs10b.py (copied here from the cloud).
- Running in the cloud: p1 growth on the 5 seen s10q chunks.

## M3 (Oct 17 07:12 PDT) first p1 look, jobs queued
- p1 on 2 seen chunks (400k): grow failures at Y 0.30/0.35/0.38/0.40/0.42: base 0/0/1/2/8, p1 1/1/3/3/6. No gain yet.
  Per shot, the growth decoders' confidence on pass-ambiguous shots swings with the growth noise.
- Queued 8 jobs 1792246053-060_R10A_s10q_g11p1_s101006..101013 (engine, t60t, C, baseline growth, p1 growth, 200k).

## M4 (Oct 17 07:22 PDT) candidates (code/build11.py = build10 + fin_sync), budgets, queue
- Expected faults per attempt (code/budget.py; copies X-type): s7fg catalyst 1.593, copies 0.247, outer 6.89 |
  s10q 1.316, 0.207, 6.61 | s10e4 (cat_every 4, zevery 4) 1.053, 0.191, 4.89 | s10f (s10q + fin_sync) 1.333, 0.215,
  7.35 | s10f4 (fin_sync + every 4) 1.066, 0.199, 5.62. MR ticks/resonator: s10q 17/780, s10e4 13/572, s10f 18/842,
  s10f4 14/634. Zero mode clean for s10f, s10e4, s10f4.
- fin_sync: full outer round after gate 2's last layer in lockstep with the last catalyst cycle; final TMX and flags
  in its measurement tick; no idle window before the growth.
- Queue: s10q 101006-9 (base + p1), screens s10f4 102201-2, s10e4 102101-2. Parked s10q 101010-13 in jobs/hold_R10A.

## M5 (Oct 17 07:45 PDT) p1 rejected, hidden hand-over flips, decoder fix flip1
- p1 (5 seen chunks): failures at Y .20/.25/.30/.35/.38/.40/.42 base 1/2/2/4/6/8/19, p1 0/2/3/4/7/9/16. Rejected.
- Targeted copy-catalyst pairs on s10q (20k): one accepted failure at est 0.27 (near tie, never survives a cut).
- Confident growth failures: the pass ends in a near tie (1.7% of production shots below 30 dB with the ideal round)
  and the split decoders enumerate the hand-over J only where iv or u is 1. A hidden flip outside that set makes the
  near tie a 45-70 dB wrong decision. Forced to the true hand-over: 66.9 -> 5.1 dB.
- flip1 (stack10/zsplit10.py, env STACK_FLIP1=1): every single flip of u outside R too. X failures 66.9 -> 4.9,
  50.5 -> 7.1, 44.1 -> 30.5, 66.2 -> 41.2 dB. Z failures unchanged (one needs a data-qubit flip, three are pass failures
  scored high by the pass decoder itself). Cost 6x decode time.
- Queue: flip1 re-decode of the laptop base growth on 101001-5 (paired, out/s10q_g11f), census growth with flip1
  (out/cen_s10q_f), screens s10f4 102201, s10e4 102101. Parked in jobs/hold_R10A: s10q 101006-13, s10f4 102202,
  s10e4 102102.

## M6 (Oct 17 07:50 PDT) tick profile, Z checks, flip1 X only
- MR ticks by cause: s7fg 24 ticks, 1063 locations = 14 outer-only (682), 8 catalyst-only incl. one with copies (261),
  2 shared (120). s10q 17 ticks, 780 = 12 outer+catalyst (619), 1 outer+catalyst+copies (58), final catalyst+copies
  (49), 3 outer-only (54). s10e4 13 / 572. s10f4 14 / 634 with no catalyst-only or copy-only tick.
- Z failures are not hand-over misses (data-qubit flips and single flips leave them unchanged). Soft Z not pursued.
- flip1 now X sector only (STACK_FLIP1=x); queued jobs rewritten.
- s10f screen 102001 (cloud 200k): Ymax 0.440, grow failures at Y .35/.38/.40/.42 0/0/1/7. Cloud pass-level screens
  s10f4 102211, s10e4 102111 running.

## M7 (Oct 17 08:00 PDT) fewer catalyst cycles rejected, final design path
- Pass-level screens (cloud 200k, training seeds): s10e4 Ymax 0.500 with a confident F = 0.5 failure at Y 0.048;
  s10f4 Ymax 0.492, F = 0.5 failure at Y 0.266 (est 2.3e-7); targeted pairs on s10f4: two F = 0.5 failures at est
  4.6e-5 and 6.7e-4 (2-fault catalyst class through 4 CC layers between checks). Rejected s10e4, s10f4.
- s10f (fin_sync, every 3): Ymax 0.440, not pursued.
- Final candidate: s10q pass + flip1-X growth. Cloud: flip1 census growth, random pair test 60k. Fresh held-out
  seeds: laptop 101006-101099 (jobs in jobs/hold_R10A), cloud 101101-101199 (s10qc = cloud build of s10q).

## M8 (Oct 17 08:08 PDT) s10q + flip1-X passes the checks; held-out runs started
- Census (171,554 single-fault rows) through flip1-X growth: clean in every adopted arm.
- Random pair test (s10qc, strat k=2, 60,000): clean. Targeted copy-catalyst pairs (20,000): one accepted failure at
  est 0.27 (near tie, rank 0.9997); flip1-X growth re-decode running.
- Held-out: cloud s10qc 101101-101106 (flip1-X growth). Laptop queue unchanged (flip1 paired 101001-5, census f,
  fresh 101006-7); 101008-10 in jobs/hold_R10A.

## M9 (Oct 17 08:28 PDT)
- REPORT.md write refused in the cloud; the report goes into the final message.
- Fresh held-out pass level (cloud s10qc 101101-2, 400k): Ymax 0.4448, pass:C failures 0 to Y 0.40, 1 at 0.42.
- X data-qubit flips add nothing. Decoder = flip1-X. hold_R10A also has s8f SD6 flip1-X re-decodes (88201-3) and a
  both-sector flip job for 101002.
