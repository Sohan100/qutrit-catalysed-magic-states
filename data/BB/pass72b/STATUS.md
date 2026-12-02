# pass72b status log (times are cluster local)
2026-10-27 03:28:13 setup: folder created, pass72 code and review scripts copied to code/ and code/review/
2026-10-27 03:40:39 screening dev: first builds of the qsurf 5x3 pass with colz rounds (SD6 1e-3, every 1 and 2)
2026-10-27 03:49:10 screening v1 started on hertz (15 variants, 6000 attempts each, logs/screen_v1.jsonl); dev census SD6 B=1883, SI1000 B=2924 for dev2 (cat_every 2)
2026-10-27 03:58:53 screening v1 finished (logs/screen_v1.jsonl, 25 lines); v2 started on hertz (15 variants: slack, cadence, colz on/off, SI1000 copy pools)
2026-10-27 04:05:45 screening v2 finished; v3 started (catalyst cycle patterns of 4, 5 and 6 cycles per gate, SD6 and SI1000 at 1e-3)
2026-10-27 04:10:54 screening v4 started on glaser (P5b pattern: SI1000 tuning, 5e-4 points, colz on/off)
2026-10-27 04:13:33 screening v5 started on hertz (SI1000 tuning: catalyst not waiting for copy flags, colz measurement alignment)
2026-10-27 04:17:38 screening v4, v5 finished; v6 started on hertz (SI1000: colz rounds after a layer placed after the next cycle, measurement alignment)
2026-10-27 04:20:44 screening v6 finished; v7 started on hertz (SI1000: colz resets and measurements moved into existing reset/measure ticks after placement)
2026-10-27 04:23:07 screening finished (v1 to v7). Chosen: P5b cadence (cycles after layers 1,3,4,5,6), colz slack 3, one soft prep cycle; SI1000 two reused copy pools reset late, colz resets/measurements aligned. Building the four production PIRs
2026-10-27 04:23:10 production PIRs built (pir/p72b_*), logs/mkpir_*.log
2026-10-27 04:26:41 class checks started on glaser (SD6 bracket sets and A_4)
2026-10-27 04:26:42 noiseless check done (checks/noiseless.jsonl)
2026-10-27 04:26:43 single-fault tests started on hertz (SD6 and SI1000 at 1e-3, three draws per fault)
2026-10-27 04:27:51 calibration chunks started on glaser (code/queue_cal.txt)
2026-10-27 04:39:01 single-fault tests restarted on hertz (GARI once per distinct syndrome, 4 tasks); quick one-draw census of the production PIRs: B = 1704 SD6, 1911 SI1000
2026-10-27 04:43:59 single-fault tests finished: SD6 96238 faults x 3 draws, SI1000 159333 x 3, no fault kept and wrong; census B = 1703.5 SD6, 1911.3 SI1000 (checks/census.*). GO for production
2026-10-27 04:44:02 production phase 1 started (engine and joint GARI-NMS-8, 16 chunks of 50,000, code/queue_prod.txt, seeds 220101-220116); second calibration runner on hertz
2026-10-27 04:49:20 class checks so far: bracket sets SD6 done-ish and SI1000 running (X1X2X3X4 accepted wrong at 71-72 dB on every column, X1X2X3 55-63 dB, X2X3X4 36-52 dB, X2X3 and X1X4 ties at 0 dB); A_4 = 0.034 SD6, 0.081 SI1000
2026-10-27 05:01:14 stage queue prepared (code/queue_stage.txt): stage 1 threshold 40 dB at SD6 5e-4, SI1000 5e-4, SD6 1e-3 (code/stage_thr.txt); SI1000 1e-3 waits for its calibration
2026-10-27 05:07:06 calibration SD6 5e-4 done: 12 GARI failures, all full gaps <= 14.4 dB, stage 1 (40 dB) flags all 14 rows below 30 dB, no miss
2026-10-27 05:07:24 class checks: bracket sets done for both noise models (checks/bracket.*); second class runner on glaser
2026-10-27 05:23:34 the first masked window runs placed no masks (a name comparison bug in classes72b.py, fixed); requeued as lines 15-18 of queue_class.txt with the same seeds
2026-10-27 05:38:04 class checks: Z_L sets done (5-fault failing set at 71-72 dB as expected); two-fault half-cancelled windows done: only 3-layer windows fail, at 1.6 to 8 dB (ties); stuck control SD6 running (a 5-fault set fails 28 of 20,000 shots)
2026-10-27 05:42:51 stuck-control SI1000 failed at once (SI1000 fan-out is H CZ H, classes72b.py looked for CX only; fixed) and was requeued as line 19 with the same seed
2026-10-27 05:54:15 stage queue: stage72.sh and stage1b.sh had Windows line endings (edited from the laptop), so lines 1-12 failed at once; fixed the line endings and cleared the claim markers of lines 1-12
2026-10-27 05:54:47 class checks: stuck control SD6 done (stick, unstick and an X_L completion after the last gate-1 layer: 28 and 20 of 20,000 shots accepted, all F=1/4 at 71.4 dB, so the 5-fault set exists); random pairs done (SD6 0 wrong of 1,310 accepted pairs, SI1000 1 pair wrong at 0 dB); masked windows SD6 done (no failure below 3 faults, 3-fault ones at 8 dB, F=1/2 only at 5 faults)
2026-10-27 05:57:14 production phase 1 done: all 16 chunks decoded (SD6 Y 0.423-0.429 at 5e-4, 0.181-0.186 at 1e-3; SI1000 0.378-0.382 and 0.140-0.142); stage runners started; calibration SD6 1e-3 gaps done, SI1000 1e-3 chunk started, calib72.py queued after it
2026-10-27 06:08:30 class checks: one-mask-short window runs done (934 sets per noise, none accepted); stuck control SI1000 done (no set with a completion accepted in 20,000 shots each); SI1000 masked windows still running
2026-10-27 06:08:55 class checks all done (checks/): SI1000 masked windows: 3-fault failures only in 3- and 4-layer windows (up to 30.0 dB), 4-fault in 5-layer windows (up to 53.9 dB), F=1/2 only at 5 faults
2026-10-27 06:41:46 calibration done (logs/calib72.log, out/cal/calib_summary.json): the 40 dB first stage misses no row below 30 dB at 5e-4, but 13 of 78 (SD6) and 8 of 42 (SI1000) at 1e-3. Switching the stage off as pass72 did at SI1000 1e-3 would need the full gap of every accepted shot, about 15 s each on these nodes, some 250 CPU hours at the two 1e-3 points, so the stage stays on at 40 dB everywhere and the boards measure the two-stage rules exactly (a missed failure keeps its 30 dB credit); failgap72.sh counts the misses among production failures
2026-10-27 06:42:59 stage queue running: 4 runners on hertz, 3 on glaser, 16 chunks (first stage, rule b check, gaps of flagged and validation shots, gaps of GARI failures)
2026-10-27 06:54:50 production loosest cut from the decodes: Y 0.4261 / 0.1828 (SD6 5e-4 / 1e-3), 0.3798 / 0.1411 (SI1000); GARI failures 125, 402, 65, 191, mostly F=0 (Z errors through the X checks)
2026-10-27 07:21:44 first stage-1 output: SD6 5e-4 s220102, 334 of 21,170 flagged (1.58%), 0.24 s per shot
2026-10-27 07:45:58 glaser cut to two stage runners because another job is using it. Line 6 finishes on its own.
2026-10-27 09:51:01 SD6 5e-4: 3 of 4 chunks scored, SI1000 5e-4: 3 of 4. glaser back to three stage runners.
2026-10-27 10:12:03 SD6 5e-4 scored (out/prod/board_[ab].SD6.0.0005.json): loosest Y 0.4261, P 1.42e-3 (125 failures), no cut reaches 1e-5 because the first stage leaves 6 (a) or 5 (b) failures unflagged at full gaps -21.7 to 21.4 dB, best P 7.1e-5 / 5.9e-5 at 28.5 dB (Y 0.4231)
2026-10-27 10:39:39 SI1000 5e-4 scored: loosest Y 0.3798, P 8.46e-4 (65 failures), no cut reaches 1e-5, the first stage leaves 3 (a) or 1 (b) failures unflagged, best P 4.0e-5 / 1.3e-5 at 21.3 dB (Y 0.379). code/extra72b.py writes out/prod/extra.json (best cuts, misses, full-gap estimate)
2026-10-28 01:30:14 production phase 2 done (last chunk 2026-10-27 15:24, all 16 lines rc=0, no jobs left on hertz or glaser). Scored all four points (logs/score72.log, extra72b.log, mdtables72b.log, cost72b.log, results.csv, single_fault.csv): no cut of rules a or b reaches P <= 1e-5 at any point. At 1e-3 GARI fails 402 (SD6) and 191 (SI1000) shots, 10 and 3 of them with full gaps above 30 dB, up to 39.1 and 65.9 dB
2026-10-28 01:34:03 cleanup: removed my scratch files in tmp/ (pid files, preview symlinks, forced-run and brk work dirs, an early dev build). tmp/ keeps the screening builds (var, cand), the variant lists and the development scripts
2026-10-28 01:35:48 REPORT.md written. No pass72b jobs left on hertz, glaser or physauth.
