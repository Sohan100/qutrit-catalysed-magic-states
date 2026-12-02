# R10A2_si1000g NOTES (resumes R10A_si1000g; cloud reset on Oct 17 wiped R10A's notes)

## M0 (Oct 17 05:50 PDT) state recovered
- R10A built s10a, s10b, s10q (build10.py + catalyst10.py, resonator=global). Knobs on top of s7f: cat_sync (catalyst
  cycles in lockstep with the outer rounds), prep_sync A or B, final_merge (final TMX in the last cycle's measurement
  tick), s10q also cat_prep_info + cat_prep_soft (catalyst preparation recorded, not post-selected, so no CPREP aborts).
- Cloud build10 reproduces the laptop s10q PIR exactly (op hash). s7fm (build8, module) matches R8S's s7f PIR exactly,
  so s7fg (build8, global) is the faithful global twin of s7f.
- s10q laptop results (held out, seeds 101001-101005, 1M attempts, g11, per attempt, no CPREP aborts): census clean
  (adopted arms). grow:ZM+C Ymax 0.444, Y@1e-5 0.352 (k4, V/out 5.6k), Y@3e-6 0.189 (k0, a failure near Y 0.19-0.20
  caps it), Y@1e-6 0.189. pass:C Y@1e-5 0.423 (k4), 3e-6 0.382 (k1), 1e-6 0.365 (k0). data/merge_s10q.json.
- Tick profile (code/mrprof.py, data/mr_*.json): s7fg 24 measurement/reset ticks, 1063 resonator-idle locations
  (od 756, cd 132, cp 63, ca 36, cb 40, ox 18, oz 18). s10q 17 ticks, 780 (od 661, cd 84, cp 33, ca 2). s7fm (module
  rule) 763 (od 661, cd 69, cp 33). So s10q under the global rule pays what s7f paid under the module rule.

## M1 (Oct 17 06:55 PDT) resumed after the pause; where the s10q end-to-end loss comes from
- Worker stopped since 05:59 PDT (heartbeat), queue holds no R10A jobs (my earlier run queued none). Waiting for Sohan.
- s10q held-out 1M (seeds 101001-101005, now SEEN, not usable for decision rows): pass:C (ideal final round) keeps
  0.423 (k4) / 0.382 (k1) / 0.365 (k0), already above cultivation d1 = 3 (0.411 / 0.292 / none). The growth arm keeps
  0.352 / 0.189 / 0.189. So the end-to-end loss is in the growth stage, not the pass schedule.
- Growth-arm failures by score (dB): 76.3 Z (pass also fails, pass gZ 30.8), 68.0 X grow-only, 57.6 Z (recovered,
  pass fails), 55.6 X, 54.6 X, 52.8 X, 48.5 Z, 42.8 Z (pass gZ 7.8), 41.4 X ... Grow-only X failures (pass fine) are
  R8G's class G, the Z ones where the pass decoder was unsure are R8G's J tail. R8G's fix (cut on the pass est) uses
  the pass decoder WITH the ideal final round, which a real protocol does not have, so we do not adopt it.
- Standalone growth 7x7 -> 11x11 (off2d, 5 rounds, perfect patch, SI1000 1e-3): graphlike distance 7 both sectors,
  raw matching failure 2.7e-5 (X), 3.9e-5 (Z) per shot (2M shots, ana/gsim.py).

## M2 (Oct 17 06:55 PDT) growth diagnosis and the p1 test
- Standalone growth (perfect patch) with the complementary gap (ana/ggap.py, 1M shots per sector): X 33 raw failures,
  0 at gap >= 40 dB (acceptance 0.998); Z 39 raw, 0 at gap >= 30 dB. So the growth alone is clean where our cut sits.
  The confident growth-arm failures need the pass's end state: after the last noisy outer round (t139) the outer data
  idle 17 ticks (column 6 CC layer, the catalyst's last cycle, flags, final TMX at t156 with 2p on all 49 data under
  the global rule), about one round of noise with no syndrome, right before the growth seam.
- The only PS detectors of s10q are the 6 copy flags (CPF) at t156: engine aborts 21.2% of attempts are all flags.
- Candidate p1: one noisy round of the 7x7 code alone before the growth (GrowthV pre_rounds=1, distance 7 both
  sectors, +97 qubit-rounds per growth). Pass PIR unchanged. Code: code/stack10 (R7D stack7 copy, env
  STACK_GROWTH_KW, STACK_GROWTH_EXTRA_QR, r2iC/r2iV fallbacks), code/hist10.py (env HIST_SRCDIR), code/grun.sh,
  code/cmpgrow.py, code/mkjobs10b.py (chunk jobs with several growth variants). hist10 reproduces the laptop
  hist_s10q.json bin by bin. Cloud growth samples differ from the laptop's (stim RNG), the method is identical.
- Running (cloud, PIDs of grun.sh children): p1 growth on the 5 seen s10q chunks -> out/s10q_p1/.

## M3 (Oct 17 07:12 PDT) first p1 look, jobs queued
- p1 on 2 seen chunks (101001-2, 400k attempts, cloud growth) vs the laptop baseline growth on the same pass shots:
  grow failures at Y 0.30/0.35/0.38/0.40/0.42: base 0/0/1/2/8, p1 1/1/3/3/6. No gain so far. Per shot, p1 removes
  the baseline's confident Z failures where the pass decoder was unsure (gZ 42.8 -> 7.8, 40.8 -> 13.1), but other
  pass-failed shots become confident (24.5 -> 62.2, 28.0 -> 52.7): the growth decoders' confidence on pass-ambiguous
  shots swings with the growth noise.
- Queued 8 laptop jobs (worker still down): 1792246053-060_R10A_s10q_g11p1_s101006..101013, each engine + t60t + C +
  baseline growth (out/s10q_g11) + p1 growth (out/s10q_g11p1), 200k attempts. Fresh held-out seeds.

## M4 (Oct 17 07:22 PDT) candidates built (code/build11.py = build10 + fin_sync), budgets, queue
- First-order fault budget (code/budget.py, expected faults per attempt; copies: X-type only):
  s7fg catalyst 1.593, copies 0.247, outer 6.89 | s10q 1.316, 0.207, 6.61 | s10e4 (cat_every 4, zevery 4) 1.053,
  0.191, 4.89 | s10f (s10q + fin_sync) 1.333, 0.215, 7.35 | s10f4 (fin_sync + every 4) 1.066, 0.199, 5.62.
  MR ticks / resonator locations: s10q 17/780, s10e4 13/572, s10f 18/842, s10f4 14/634.
- fin_sync: after gate 2's last layer a full outer round runs in lockstep with the last catalyst cycle; final TMX
  and copy flags share its measurement tick, so the pass ends with a full syndrome and no idle window.
- Zero mode clean (200 shots) for s10f, s10e4, s10f4. Copy flags early (s10qe) adds an MR tick, dropped.
- Emulated interface (standalone growth after a noisy round plus the window's 3.7e-3 depolarizing): still 0
  failures at gap >= 50 dB in 1M per sector. The clean-code emulation does not explain the real confident
  failures; the pass structure (CC hooks, omitted straddling X checks, decoder model) must.
- Laptop queue now: s10q chunks 101006-101009 (base + p1 growth), screens s10f4 102201-2 and s10e4 102101-2
  (training seeds, base growth). s10q 101010-101013 parked in jobs/hold_R10A. Cloud: s10f screen 102001.

## M5 (Oct 17 07:45 PDT) p1 rejected, the hidden hand-over flip, decoder fix flip1
- p1 on all 5 seen chunks (paired pass shots, independent growth noise): failures at Y 0.20/0.25/0.30/0.35/0.38/
  0.40/0.42 base 1/2/2/4/6/8/19, p1 0/2/3/4/7/9/16. Rejected.
- Targeted copy-catalyst pair test on s10q (cloud build s10qc, 20k pairs, code/pair10.sh + pairpir.py): one accepted
  failure, X sector, pass gX 4.4 dB (est 0.27, rank 0.9997 of accepted), so it never survives a cut; the ZM growth arm
  has the same one. A 2-fault near tie in the outer X sector, not a confident failure.
- Mechanism of the confident growth failures (code/gfails.py, ana/rdiag.py with the true hand-over from the ideal
  FINAL detectors): the pass ends in a near tie (ideal-round gap 5-45 dB, 1.7% of production shots below 30 dB), and
  the split decoders take the hand-over J only over R = positions where iv or u is 1. When the true hand-over differs
  from u outside R (a growth measurement error or a data error at the hand-over), the pass part is decoded with a
  wrong FINAL and the near tie becomes a 45-70 dB wrong decision. Forced to the true hand-over the decoder returns the
  near tie (46137: 66.9 -> 5.1 dB).
- flip1 (code/stack10/zsplit10.py, env STACK_FLIP1=1): the enumeration also takes every single flip of u outside R.
  On the p1 confident failures (identical growth samples): X sector 66.9 -> 4.9, 50.5 -> 7.1, 44.1 -> 30.5,
  66.2 -> 41.2 dB. Z failures unchanged: 29135 needs a data-qubit flip (checks 18, 22 share data 39); 78299 (62.2),
  72442 (43.6), r_2593 (57.6) are pass failures the pass decoder itself scores that high; 16867 is a pass near tie
  (30.8) that the J choice lifts to 48.9. Cost: 6x the decode time; 0.6% of shots drop by more than 10 dB.
- Queue: 5 laptop jobs re-decode the laptop base growth of the seen chunks with flip1 (paired, out/s10q_g11f),
  1 job the s10q census with flip1 growth (out/cen_s10q_f), screens s10f4 102201, s10e4 102101. Parked in
  jobs/hold_R10A: s10q 101006-101013 (base+p1), s10f4 102202, s10e4 102102.

## M6 (Oct 17 07:50 PDT) tick-profile summary, Z-sector checks, flip1 X only
- MR ticks grouped by who measures/resets (code/mrprof.py): s7fg 24 ticks, 1063 locations = 14 outer-only (682),
  8 catalyst-only incl. one with copies (261), 2 shared (120). s10q 17 ticks, 780 = 12 outer+catalyst (619), 1 outer+
  catalyst+copies (58), the final catalyst+copies tick (49), 3 outer-only (54; two are the noiseless final round).
  s10e4 13 ticks, 572. s10f4 14 ticks, 634, no tick where only the catalyst or the copies measure.
- Z failures are not hand-over misses: data-qubit flips (flipD) and single flips leave them unchanged; the true
  hand-over is costlier than the decoder's choice (29135) or the pass decoder itself is confident (78299 62.2 dB).
  Soft Z (ZT summed odds) lowers them by 1-10 dB but a good shot also drops 5.6 dB; not pursued.
- flip1 now X sector only (STACK_FLIP1=x, cost about 3x the base decode). Queued laptop jobs rewritten to it.
- s10f screen 102001 (cloud, 200k, training): Ymax 0.440, grow failures at Y .35/.38/.40/.42 0/0/1/7, one confident
  X failure (43.9 dB, pass gX 27.3, a hidden-flip type). Same range as one s10q chunk. Cloud pass-level screens of
  s10f4 (102211) and s10e4 (102111) running.

## M7 (Oct 17 08:00 PDT) fewer catalyst cycles rejected, final design path
- Pass-level screens (cloud, 200k each, training seeds): s10q 1M Ymax 0.444, pass:C failures at Y .30/.35/.40/.42
  0/0/2/3. s10e4 (cat_every 4, zevery 4) Ymax 0.500 but a confident F = 0.5 failure at Y 0.048. s10f4 (fin_sync +
  every 4) Ymax 0.492, F = 0.5 failure at Y 0.266 (est 2.3e-7). Targeted copy-catalyst pairs on s10f4 (20k): 9
  failures, two F = 0.5 at est 4.6e-5 and 6.7e-4 (a 2-fault catalyst class that four CC layers between checks let
  through). s10f4 single-fault census at pass level clean. Verdict: fewer catalyst cycles break the fault distance
  under SI1000 here. Rejected s10e4, s10f4 (census run stopped, PIDs 3234 3306).
- s10f (fin_sync, every 3): Ymax 0.440, no pass:C failure to Y 0.40 in 200k; not pursued (p1 showed an extra round
  before the growth does not help the growth arm, and s10f adds an MR tick).
- Final candidate: s10q pass (unchanged) + flip1-X growth decoder. Running in the cloud: flip1 census growth on the
  s10q census rows (out/cen_s10q_f), random pair test of s10qc (60k strat k=2, flip1-X growth). Fresh held-out
  seeds: laptop 101006-101099 (jobs in jobs/hold_R10A, base + f growth), cloud 101101-101199 (s10qc).

## M8 (Oct 17 08:08 PDT) s10q + flip1-X passes the checks; held-out runs started
- Single-fault census, s10q rows (171,554) through the flip1-X growth decoder (zero growth noise): clean in every
  adopted arm (pass_prod 0/111,570, pass_C 0/6,696, grow_prod_ZM 0, grow_rec_ZM 0). out/cen_s10q_f/census.json.
- Random pair test, s10qc (cloud build, identical ops), engine strat k=2, 60,000 shots, flip1-X growth without noise:
  clean (pass_prod 0/46,438, pass_C 0/1,537, grow ZM 0). out/pair_s10qc_all/pairs_s7201.json.
- Targeted copy-catalyst pairs (20,000): one accepted failure at est 0.27 (pass gX 4.4 dB near tie, rank 0.9997);
  growth re-decode with flip1-X running (out/pair_s10qc_cp_cd_ca_cb_f).
- Held-out runs, cloud: s10qc seeds 101101-101106 with flip1-X growth (two queues). Laptop queue: flip1 paired
  re-decode 101001-5, census f, fresh s10q 101006-101007 (base + f); 101008-101010 waiting in jobs/hold_R10A.

## M9 (Oct 17 08:28 PDT) report file refused
- Writing REPORT.md was refused (subagents return findings as text), so the report goes into the final message.
- Fresh held-out pass level (cloud s10qc 101101-101102, 400k): Ymax 0.4448, pass:C failures 0 up to Y 0.40, 1 at 0.42.
- X-sector data-qubit flips (flipD) add nothing on the remaining X failure (77646 stays at 41.2 dB). Decoder = flip1-X.
- Laptop hold_R10A also holds s8f SD6 paired flip1-X re-decodes (88201-88203) and a both-sector flip job for 101002.

## M10 (Oct 17 09:30 PDT) first fresh held-out result for s10q + flip1-X
- Cloud s10qc 101101-101102 (400k attempts, held out, flip1-X growth, per attempt): grow:ZM+C Ymax 0.445, failures at
  Y .20/.25/.30/.35/.38/.40/.42 = 0/0/0/0/0/0/5. Y@1e-5 0.415 (k2), Y@3e-6 0.402 (k0), Y@1e-6 0.402 (k0, P90 1.4e-5).
  Highest-scoring failure 42.1 dB (base 1M had 11 at >= 40 dB, top 76.3). pass:C 0.429 / 0.419 / 0.419.
- At the base rate (8 failures by Y 0.40 per 1M) we would expect 3.2 here; P(0) = 0.04.
- Laptop not connected to the bridge since about 09:07 PDT (worker down since 05:59).
- 09:45 PDT: third cloud queue started (s10qc 101107, 101108, flip1-X) since R8C3 now runs one heavy process.
- 10:45 PDT interim, fresh flip1-X chunks 101101, 101102, 101107 (600k): grow failures at Y .30/.35/.40/.42 = 0/2/2/8,
  Y@1e-5 0.402 (k2), Y@3e-6 0.312 (k0), Y@1e-6 0.312 (k0). The two at Y <= 0.35 (101107): 60.0 dB X failure where the
  pass decoder itself was wrong at 14.2 dB (not a single-flip case), and 55.6 dB Z failure the pass decoder also
  scored 55.6 dB (a genuine pass failure).
- 10:50 PDT: the 60.0 dB X failure (101107 p_82138) is not a hand-over miss. Forced to the true hand-over the split
  X decoder still answers wrong at 60.2 dB (W 53.1 vs 67.0 nats), while t60t's pass decoder with the ideal round was
  at 14.2 dB. The split decoder's pass part and t60t disagree on this shot; a model difference, left open.
- 10:55 PDT: correction to the 10:50 note. At the exact true hand-over (no flips) the split X decoder agrees with t60t
  (pass weights 19.22 vs 22.50 nats, 14.2 dB) and the growth weights are 44.47 vs 66.09 nats, total gap 14.2 dB. The
  60 dB answer comes from another hand-over hypothesis that explains the shot 13.9 nats more cheaply than the truth:
  a genuinely heavier true error, not a decoder miss.
- 11:00 PDT: fresh flip1-X held-out 1M (101101-4, 101107): grow failures at Y .25/.30/.35/.38/.40/.42 = 1/1/3/3/4/14,
  Y@1e-5 0.401 (k4, V/out 4.9k), Y@3e-6 0.312 (k1, P 2.4e-6, V/out 6.3k), Y@1e-6 0.229 (k0, P90 1.0e-5, V/out 8.6k).
  pass:C 0.425 / 0.413 / 0.373. Base decoder (R10A held-out 1M): 0.352 / 0.189 / 0.189. Remaining confident
  failures: 70.2 and 60.0 dB X with the pass decoder itself wrong at 23.2 and 14.2 dB, 55.6 / 46.4 / 42.0 dB Z (pass
  decoder wrong or near tie), 42.1 dB X. Z-sector single and data-qubit flips leave the Z ones unchanged.
- 11:32 PDT: fresh flip1-X held-out 1.2M (101101-4, 101107-8): Y@1e-5 0.401 (k5, V/out 4.9k), Y@3e-6 0.312 (k1,
  P 2.0e-6, V/out 6.3k), Y@1e-6 0.229 (k0, P90 8.4e-6, V/out 8.6k); failures at Y .25/.30/.35/.40/.42 = 1/1/3/5/17.
  pass:C 0.425 / 0.413 / 0.374. 101105-101106 still in the growth stage. Laptop still unreachable.

## M11 (Oct 17 12:20 PDT) final held-out scoreboard, s10q + flip1-X (cloud, seeds 101101-101108, 1.6M attempts)
- grow:ZM+C per attempt, end to end 11x11 (data/hist_s10qc_flip1x_heldout.json): Ymax 0.444, Y@1e-5 0.402 (k7, P90
  1.8e-5, V/out 4.9k), Y@3e-6 0.346 (k2, P 2.7e-6, P90 9.6e-6, V/out 5.7k), Y@1e-6 0.229 (k0, P90 6.3e-6, V/out 8.6k).
  Failures at Y .25/.30/.35/.40/.42 = 1/1/3/6/18. P at Y 0.258 / 0.292 / 0.35 / 0.40 / 0.411 = 1.8e-6 / 1.6e-6 /
  4.5e-6 / 8.2e-6 / 1.2e-5. pass:C (ideal round) 0.425 / 0.413 / 0.374.
- vs cultivation d1 = 3 (0.411 / 0.292 / none, floor 2.54e-6 at Y 0.258): lose 1e-5 by 0.009, win 3e-6 (central),
  reach 1e-6 (central, not at 90%). vs s7fg at Y 0.297 (5 in 178k): 1 in 476k, conditional binomial p = 0.007.
- vs the base decoder (R10A held-out 1M): failure rate at Y 0.40 2.0e-5 -> 9.4e-6 (p 0.12), at 0.42 4.5e-5 -> 2.7e-5
  (p 0.08), unpaired. Confident failures left (>= 40 dB, 8 in 1.6M): six where the pass decoder with the ideal round
  is itself wrong (growth then lifts its confidence), two growth-only.
- No R10A cloud process running. Laptop unreachable since about 09:07 PDT; its R10A queue (8 jobs) and hold_R10A
  (2 fresh s10q chunks, 3 s8f SD6 flip1-X re-decodes, 1 both-sector flip job) wait for the worker.
