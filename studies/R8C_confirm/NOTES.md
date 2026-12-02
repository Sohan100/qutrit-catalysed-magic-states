# R8C3_confirm NOTES (resumes R8C_confirm and R8C2_confirm; started 05:45 PDT Oct 17)

## M0 05:50 PDT Oct 17, inventory
- R8C cloud NOTES and cloud chunks were lost in the reset. Laptop holds R8C's code, pir, out, cult and jobs records.
- Finished R8C chunks on the laptop (200k attempts each, held out): s8f SD6 5e-4 s90001-90005, s8f SD6 2e-3
  s90101-90105, s7f 5e-4 s90201-2, s7f 2e-3 s90301-4, s8fW2 2e-3 s90451-2, s7fW2 2e-3 s90551-2, s7f 1e-3 s90601-2.
  s7f and s7fW2 are SI1000 module rule, so we do not use them. s8f p002 s90106-90108 were parked and never ran.
- R8C seeds used: 90001-90005, 90101-90108, 90201-90202, 90301-90304, 90451-90452, 90551-90552, 90601-90606, cloud 908xx
  (lost). Cultivation: 91001-91005, 91101-91106, 91201-91202, 91301, 91401, 91421.
- Our new seeds: s8f 5e-4 90011-90049, s8f 2e-3 90111-90149, SI1000 design 5e-4 90051-90099 and 2e-3 90151-90199,
  cultivation 91501-91599.
- Cultivation samples: R8C cult (SI1000 d3 5e-4 x5, uniform d3 5e-4 x6, SI1000 d3 2e-3 x2, uniform d3 2e-3 x1,
  d5 5e-4 x1 each), campaign R5C_campaign/cult/out (d3 5e-4 33 each so far, d5 5e-4 4 each), R7V_cultvol/out
  (one chunk per noise, d1, p with volume records, seeds 79001-79020).
- R7V's cult_volume.json is lost. We recompute EV per attempt from R7V's npz (hist and vol_qt_total).
- Laptop VM has numpy but no scipy. Merges with Poisson limits run in the cloud.
- Timing: s8f chunk without D takes about 13 min at 5e-4 and about 75 min at 2e-3 (growth 55 min).

## M1 06:30 PDT Oct 17 (after the pause, resumed as R8C3 in workflow w5p7os8nf)
- Worker stopped since 05:59 PDT (heartbeat). Our 6 jobs wait in jobs/queue: s8f 2e-3 s90111-90114, s8f 5e-4
  s90011-90012. Do not queue them again.
- s8f SD6 merges of R8C's 5 laptop chunks per p (merge8, grow:ZM+C, plain = per attempt, every abort counted):
  5e-4 (1M attempts, f_cprep 0.057): Ymax 0.6886, Y@1e-5 0.6625 (k8), Y@3e-6 0.6572 (k3), Y@1e-6 0.6539 (k1), V/out
  2954 / 2979 / 2994. No failure up to Y 0.650 (650k kept). Restart view 0.702 / 0.697 / 0.693.
  2e-3 (1M, f_cprep 0.208): Ymax 0.179, every target only at Y 0.0543 (k0, V/out 20.0k). First failure at Y 0.06.
  P(Y): 0.07 4.3e-5 (k4), 0.10 7.7e-5 (k10), 0.12 1.6e-4 (k23), 0.15 8.2e-4 (k139).
- Cultivation from the laptop npz (R8C cult + campaign out + R7V out, final npz only), code/c3_hist.py (laptop) and
  code/c3_merge.py (cloud). EV per attempt and f_inj from R7V's chunk (EV = sum(hist*vol_qt_total)/n/tpr).
  uniform d3 5e-4 (48 files, 82.7M): 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68), V/out 7.4k / 7.8k / 8.2k, floor
  4.65e-7 at Y 0.494. SI1000 d3 5e-4 (46 files, 80.1M): 0.6971 (k681) / 0.6710 (k166) / 0.6373 (k88), 7.3k-8.0k.
  uniform d5 5e-4 (10.4M): 0.2269 / 0.2266 / 0.2264 (k32/11/2), 11.5k. SI1000 d5 5e-4 (11.8M): 0.1863 / 0.1855 / 0.1855.
  uniform d3 2e-3 (1.8M): Y@1e-5 0.0329 (k1), min P 8.4e-6. SI1000 d3 2e-3 (3.6M): 0.0455 (k3), min P 4.5e-6.
  d5 2e-3 (R7V only, 1M each): Ymax 0.0028 uniform, 0.0013 SI1000, no failures in the kept set.
  f_inj (R7V): uniform 0.093 (5e-4), 0.323 (2e-3); SI1000 0.077, 0.272. EV d3: 5247 / 2384 uniform, 5073 / 2242 SI1000.
- Cloud cultivation sampler set up in cultsrc (GSJ_SRC=cultsrc/gsj/src from the laptop tarball). 2033 shots/s per
  core on uniform d3 2e-3, about 4x a laptop thread. Seed 91599 burned on a 90 s test (not counted).
- Cultivation seeds plan: uniform d3 2e-3 91501-91519, SI1000 d3 2e-3 91521-91539, uniform d3 5e-4 91541-91549,
  SI1000 d3 5e-4 91551-91559, uniform d5 2e-3 91561-91569, SI1000 d5 2e-3 91571-91579, d5 5e-4 91581-91598.
- 06:29 started cloud PID 659: cult uniform d3 2e-3 s91501 (3300 s, checkpoint 600 s) -> cult/.

## M2 06:35 PDT Oct 17, cloud runner
- code/crun.py runs a laptop job JSON in the cloud ({DATA}=@QCAT_ROOT@/data, engine/protosim). The laptop PIRs
  carry @QCAT_ROOT@ paths, so pir/s8f_SD6_* in the cloud have them rewritten (LUT and code files md5-identical to the
  laptop's). Cloud chunk s90049 (5e-4) took 4 min (engine 20 s, t60t 42 s, pass 35 s, growth 140 s), laptop 13 min.
  Its summary matches the laptop chunks (137.7k accepted, 27 failures, V 1957 per attempt).
- Cloud seeds: 5e-4 from 90049 down, 2e-3 from 90149 down. Laptop: 5e-4 from 90011 up, 2e-3 from 90111 up.
- code/cloop.sh PID 882 runs jobs/cloud/list1.txt: s90048, 2e-3 s90149, 5e-4 s90035-90047. Cult PID 661 (shell 659).
- code/score8c.py: scoreboard per (noise, p) with matched-yield binomial test.

## M3 06:50 PDT Oct 17
- Cloud 2e-3 chunk s90149: engine 15 s, t60t 143 s, pass 46 s, growth about 14 min (laptop 55 min). So about 18 min
  per 2e-3 chunk and 4 min per 5e-4 chunk on one cloud core.
- R10A2 has not reported a design (its NOTES M1: s10q growth arm loses to cultivation, it is still working).
- Laptop worker still stopped (heartbeat 05:59 PDT).

## M4 07:30 PDT Oct 17
- Cloud cult uniform d3 2e-3 s91501 done (4.39M attempts, 1332 shots/s with both cores busy). Pooled uniform d3 2e-3
  (6.21M): does NOT reach 1e-5, min P 1.47e-5 at Y 0.0328 (k5). The earlier 0.0329 (k1) was a fluctuation.
  data/cult/cc_*.json are cloud-run summaries (code/c3_hist_files.py), pooled with the laptop summaries.
- Started cloud cult SI1000 d3 2e-3 s91521 (python PID 2484, shell 2482), until about 08:20.
- s8f 2e-3 with 6 chunks (1.2M): Y@1e-5 0.0645 (k1), 3e-6 and 1e-6 only at 0.0544 (k0). At matched Y 0.0544 ours P
  1.15e-5 (k1 of 65k) against cultivation d1 = 3 2.8e-5 (k16 of 340k), p 0.22.
- s8f 5e-4 with 12 chunks (2.4M): 0.6579 (k21) / 0.6563 (k9) / 0.6539 (k3), V/out about 2.98k. At cultivation's
  Y@1e-6 (0.6424) ours k0 of 1.54M (P90 1.5e-6) against 8.3e-7 (k68), p 0.14.
- Plan: core 1 finishes 5e-4 list1 (to 22 chunks), core 2 2e-3 list2 after the SI1000 cultivation run.
  Loop B PID 3120.

## M5 08:05 PDT Oct 17
- Loop1 done 08:00 (5e-4 s90035-90049 in the cloud). Loop A runs list2 (2e-3) as PID 3116 (parent shell 3115).
- s8f 5e-4, 20 chunks (5 laptop + 15 cloud, 4M attempts, f_cprep 0.0569), per attempt: Ymax 0.6885,
  Y@1e-5 0.6596 (k34, V/out 2968), Y@3e-6 0.6561 (k12, 2983), Y@1e-6 0.6539 (k4, 2993). Restart view 0.699 / 0.696 / 0.693.
  No failure up to Y 0.645 (2.58M kept, P90 8.9e-7). At cultivation d1 = 3's Y@1e-6 (0.6424): ours k0 of 2.57M,
  P90 9.0e-7 (below 1e-6 at 90%), against cultivation P 8.3e-7 (k68 of 53.1M), one-sided p 0.040.
  Cultivation d1 = 3 uniform keeps more at 1e-5 (0.7126) and 3e-6 (0.6752). Our Ymax 0.6885 is below its Y@1e-5.
  ana/score_SD6_p0.0005.json.

## M6 08:25 PDT Oct 17
- Cloud cult SI1000 d3 2e-3 s91521 done (4.44M). Pooled SI1000 d3 2e-3 (8.04M, 4 files): does NOT reach 1e-5, min P
  1.80e-5 at Y 0.031 (k7). P(Y): 0.04 2.6e-5 (k14), 0.05 2.8e-5 (k19), 0.06 2.9e-5 (k24), 0.08 5.2e-5 (k49).
- Loop B (PID 3122) started 08:19 on list2. Both cores now run s8f 2e-3 chunks (about 22 min each with both busy).
- 08:55 interim s8f 2e-3, 9 chunks (1.8M): Y@1e-5 0.0647 (k1, V/out 16.8k), 3e-6 and 1e-6 only at 0.0546 (k0 of 98k,
  P90 2.3e-5, not resolvable to 1e-6 with our budget). Matched yield 0.0546: ours k0 of 98k vs cult d1 = 3 uniform
  k16 of 340k (P 2.8e-5), p 0.017. At 0.0647: ours k1 of 116k vs k21 of 402k, p 0.027.

## M7 09:20 PDT Oct 17, R10A2's SI1000 design at other p
- R10A2 NOTES M7-M9: final candidate s10q pass (unchanged) + flip1-X growth decoder (STACK_FLIP1=x, stack10), census
  and pair tests clean, held-out runs at 1e-3 under way, REPORT.md refused (report in its final message). We treat
  this as its reported design and run it at 5e-4 and 2e-3 under the global rule.
- code/mk10c.py builds s10q from R10A2's protocol.json with build10 (read only) into pir10/. Our 1e-3 build equals
  R10A2's s10q PIR except the LUT path (@QCAT_ROOT@ prefix). Built s10q_SI1000_{0.0005,0.002} (168 ticks, 14970 loc).
- code10/ holds a copy of R10A2's stack10 and hist10.py (path to our copy). code/mkjobs10c.py writes chunk jobs
  (engine, t60t, C, flip1-X growth, points, hist10) into out10/. Seeds 90051-90099 (5e-4), 90151-90199 (2e-3).
- Cloud load: R10A2 runs 2 growth processes, so our loops share 2 cores with them. Killed our loop B bash (PID 3122)
  so it stops after s8f 2e-3 s90143 (crun PID 5689). Loop C (waiter PID 5938) then runs jobs/c10/list10.txt.

## M8 09:50 PDT Oct 17, s8f 2e-3 has confident failures
- 13 chunks (2.6M, 5 laptop + 8 cloud): two confident failures appeared, -71.5 dB (s90143) and -62.6 dB (s90144), so
  P(Y) is 2.9e-5 at Y 0.010 (k1) and 1.4e-5 to 1.9e-5 at Y 0.02-0.035 (k1-2). Y@1e-5 falls to 0.0087 (k0), which is
  just the stretch before the first confident failure, so ours does NOT reach 1e-5 at 2e-3 in a resolved sense. The
  earlier 0.0647 (1.8M) was a fluctuation. Rate fits the 3-fault catalyst class (1 in 8.2M at 1e-3, x8 at 2e-3).
- Matched yield vs cultivation d1 = 3 uniform (6.21M): Y 0.0328 ours 1.76e-5 (k2 of 85k) vs 1.47e-5 (k5 of 204k);
  0.05 1.15e-5 (k2) vs 2.58e-5 (k14), p 0.11; 0.065 2.35e-5 (k5) vs 3.32e-5 (k21), p 0.18; 0.08 5.4e-5 (k14) vs
  3.5e-5 (k26); 0.10 8.8e-5 vs 4.8e-5; 0.15 8.4e-4 vs 1.3e-4. Draw at low Y, cultivation better above Y 0.08.

## M9 09:50 PDT Oct 17, s10q (SI1000 global, flip1-X) first look at 5e-4
- s10q 5e-4 s90051 (200k, cloud, 16 min with contention, growth 792 s): no CPREP aborts, Ymax 0.684, 19 failures,
  V 2268 per attempt (V/out about 3.4k at Y 0.66). No failure up to Y 0.660 (132k kept), first at Y 0.665.
  Cultivation SI1000 d1 = 3 5e-4: 0.6971 / 0.6710 / 0.6373, Ymax 0.7207.
- R10A2 runs 3 cloud processes now (load 4). Our loop A (PID 3116) on s8f 2e-3, loop C2 (PID 6495) on
  jobs/c10/list10b.txt: s10q 2e-3 s90151, then 5e-4 s90052-90058.
- 10:20 killed loop A bash (3116); it stops after s8f 2e-3 s90140 (crun 6543). Waiter 6855 then runs list10b (s10q 5e-4) as loop D. Remaining s8f 2e-3 jobs 90139-90135 not run.

## M10 10:32 PDT Oct 17, s8f 2e-3 final pool (15 chunks, 3.0M attempts: laptop 90101-90105, cloud 90140-90149)
- Per attempt: Ymax 0.1796, Y@1e-5 0.0527 (k2 of 158k, P 9.5e-6, P90 3.4e-5, V/out 20.6k), Y@3e-6 and Y@1e-6 only
  0.0087 (k0 of 26k, the stretch before the first confident failure, P90 8.8e-5: not resolved). Restart view 0.0666.
- Matched yield vs cultivation d1 = 3 uniform (6.21M, never below 1.47e-5): Y 0.0328 1.52e-5 (k2) vs 1.47e-5 (k5),
  p 0.59; Y 0.0527 9.5e-6 (k2 of 158k) vs 2.59e-5 (k15 of 328k), p 0.051; Y 0.065 2.0e-5 (k5) vs 3.3e-5 (k21), p 0.10;
  Y 0.08 4.7e-5 vs 3.5e-5; 0.10 9.2e-5 vs 4.8e-5; 0.15 8.6e-4 vs 1.3e-4.
- d1 = 5 uniform 2e-3 (R7V only, 1.05M): Ymax 0.0028, kept 2.2k with k0 (P unresolved).
- 10:52 s10q 5e-4, 2 chunks (400k, no CPREP aborts): Ymax 0.6845, Y@1e-5 0.6713 (k2), 3e-6 0.6642 (k1), 1e-6 0.6608
  (k0), V/out 3.38k-3.43k. Cultivation SI1000 d1 = 3: 0.6971 / 0.6710 / 0.6373 (V/out 7.3k-8.0k). Needs more chunks.
- 11:31 s10q 5e-4, 4 chunks (800k): 0.6711 (k5) / 0.6641 (k2) / 0.6613 (k1), V/out 3.38k-3.43k, no failure to Y 0.660.
  s10q 2e-3 s90151 growth (flip1-X) still running, 7 blocks after 85 min. Laptop not connected since 09:25 PDT.
- 11:52 s10q 2e-3 s90151 done (2 h under contention): Ymax 0.179, k0 up to Y 0.072 (14k kept, P90 1.6e-4), P(0.10)
  1.0e-4 (k2), P(0.12) 2.9e-4 (k7), P(0.15) 1.3e-3 (k41). Cultivation SI1000 d1 = 3 2e-3: P(0.10) 7.1e-5, P(0.12)
  9.8e-5, P(0.15) 1.9e-4, Ymax 0.272, never below 1.8e-5. Appended s10q 5e-4 s90059-90061 to list10b.
- 12:24 R10A2's cloud runs ended. Loop E: s10q 5e-4 s90062-90063. Loop F (after crun 8468): s8f 2e-3 s90139.

## M11 13:00 PDT Oct 17, final pools (code/final.sh -> ana/final_boards.txt, ana/score_*.json)
- SD6 5e-4, s8f 20 chunks (4.0M): 0.6596 (k34) / 0.6561 (k12) / 0.6539 (k4), V/out 2968 / 2983 / 2993, restart 0.699 /
  0.696 / 0.693. Cult d1 = 3 uniform (82.7M) 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68), V/out 7364 / 7771 / 8168,
  folded 0.786 / 0.745 / 0.709. d1 = 5 (10.4M) 0.2269 / 0.2266 / 0.2264 (k32/11/2), 11.5k. Matched: Y 0.6424 ours k0 of
  2.57M (P90 9.0e-7) vs 8.3e-7 (k68), p 0.040. Y 0.650 1.9e-7 (k1) vs 1.9e-6 (k128), p 0.016. Y 0.660 1.3e-5 (k42) vs
  2.2e-6 (k153).
- SD6 2e-3, s8f 16 chunks (3.2M, + s90139): Ymax 0.1795, Y@1e-5 0.0472 (k2, P 9.9e-6, P90 3.5e-5, V/out 23.1k), restart
  0.0596. 3e-6 and 1e-6 only at 0.0087 (k0, before the first confident failure, P90 8.2e-5). Cult d1 = 3 uniform (6.21M)
  never below 1.47e-5 (k5, Y 0.033), Ymax 0.292. Matched: Y 0.033 1.4e-5 (k2) vs 1.5e-5 (k5). Y 0.047 1.5e-5 (k3) vs
  2.5e-5 (k13), p 0.16. Y 0.065 2.6e-5 (k7) vs 3.3e-5 (k21). Y 0.08 5.0e-5 (k16) vs 3.5e-5 (k26). Y 0.10 9.4e-5 (k35)
  vs 4.8e-5 (k44). Y 0.15 8.5e-4 vs 1.3e-4. d1 = 5 (1.05M) Ymax 0.0028, k0 in 2.2k kept.
- SI1000 5e-4, s10q + flip1-X 13 chunks (2.6M, no CPREP aborts): Ymax 0.6849, 0.6651 (k21) / 0.6628 (k6) / 0.6388 (k1),
  V/out 3413 / 3424 / 3553. Confident failures at -93.5 dB (s90060) and -58.4 dB (s90058) put a floor of about 6e-7 to
  1.2e-6 over Y 0.50-0.65. Cult d1 = 3 SI1000 (80.1M) 0.6971 (k681) / 0.6710 (k166) / 0.6373 (k88), V/out 7278 / 7561 /
  7961, folded 0.755 / 0.727 / 0.691. d1 = 5 (11.8M) 0.1863 / 0.1855 / 0.1855. Matched: Y 0.637 6.0e-7 (k1 of 1.66M) vs
  1.0e-6 (k88), p 0.23. Y 0.65 1.2e-6 (k2) vs 1.2e-6 (k107). Y 0.66 1.6e-6 (k3) vs 1.8e-6 (k144).
- SI1000 2e-3, s10q 1 chunk (200k): Ymax 0.179, k0 to Y 0.072 (14k kept, P90 1.6e-4), P(0.10) 1.0e-4 (k2), P(0.12)
  2.9e-4 (k7), P(0.15) 1.3e-3 (k41). Cult d1 = 3 SI1000 (8.04M) never below 1.80e-5 (k7, Y 0.031), P(0.10) 7.1e-5 (k84),
  P(0.12) 9.8e-5 (k138), Ymax 0.272. d1 = 5 (1.05M) Ymax 0.0013.
- Seeds used by R8C3: s8f 5e-4 cloud 90035-90049, 2e-3 cloud 90139-90149, s10q 5e-4 90051-90063, 2e-3 90151,
  cultivation 91501, 91521, 91599 (burned test). Laptop queue (unrun): s8f 2e-3 90111-90114, 5e-4 90011-90012.
  Cloud job files for s8f 2e-3 90135-90138 were made but never run (seeds still free).
- No R8C3 cloud process is running. Laptop unreachable since about 09:25 PDT.
- 13:05 REPORT.md write refused (subagent rule), report text goes in the final message. Laptop still unreachable, so laptop NOTES.md stops at M4.
