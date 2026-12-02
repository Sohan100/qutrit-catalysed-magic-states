# Review 1 of the BB decoder benchmark

Reviewer 1, 25 Oct 2026. Scope: everything in studies/BB/decoders (REPORT.md, LITERATURE.md, code/, out/, shots/, dem/, circuits/, results.csv, paired.csv, hybrid*.csv, reference_audit.csv). My scripts and outputs sit in studies/BB/review1_work. I wrote nothing in studies/BB/decoders except this file.

## Verdict

Approve. I found no major issue. The central result holds up: GARI-NMS-8 on the full DEM fails 1.8 to 6 times less often than Relay-BP-5 at every point with enough failures to rank, on identical shots and on DEMs I verified to be the same noise. My fresh-seed re-run reproduces the gap (section 6). Several statements in the summary and REPORT.md are wrong or overstated and should be corrected before anyone quotes them (section 7). None of them changes which decoder to use.

## 1. Same shots, same DEMs

- Shots. All 420 shot files carry a seed equal to `seed_of(stem, block)`, and all 420 seeds are distinct. Every decoder reads these files through `points.load_block`. Split decoders get `dets[:, zsel]`, GARI and the joint references get all detectors of the same shots.
- Paired counts. I recounted failures from out/ on shared blocks for eight pairs. All match paired.csv and the REPORT exactly, for example GARI-8 against Relay-BP-5 at [[72,12,6]] SD6 1e-3 (8 and 35 failures, discordant 2 and 29 on 200,000 shots), SD6 2e-3 (42 and 157, 11 and 126), SI1000 1e-3 (47 and 85), SI1000 2e-3 (209 and 534), gross SD6 4e-3 (9 and 55 on 8,000).
- DEMs. I projected the full DEM onto the memory-basis detectors, XOR-combining the probabilities of mechanisms that land on the same (detectors, observables) pattern, and compared it with the split `.Z.dem` and with the `dem/*.npz` matrices the BP decoders load. At [[72,12,6]] SD6 2e-3, SI1000 2e-3, X-basis SD6 2e-3 and gross SD6 4e-3 the three agree exactly: 2,232 of 2,232 mechanisms (8,784 of 8,784 on gross), no pattern mismatches, a largest relative prior difference of 1e-15, and no undetectable logical mechanism. So the split decoders and GARI decode the same noise, and the split DEM is the exact marginal of the full one.
- GARI matrices. The adapter's one deviation from upstream (adding an abstract column when a Y mechanism's X or Z part has no single-type twin) never fires. `added_x = added_z = 0` and `obs_mismatch = 0` at all four points I checked, so the rewired graph is the paper's construction.

## 2. Noise models

`studies/BB/baseline/noise.py` hands the ideal circuit to protosim's own `NoiseModel` and `pir2stim`, so the noise is protosim's and not a reimplementation. A channel census of the compiled circuits matches protosim_spec.md section 3:

| Circuit | Channels found | Spec |
|---|---|---|
| [[72,12,6]] SD6 2e-3 | DEPOLARIZE2(p) x 2,592 (432 CX per cycle x 6); DEPOLARIZE1(p) x 792 (idles, no 1q gates since CX, RX, MX are native); X_ERROR(p) x 576 (R after, M before, on Z ancillas and data); Z_ERROR(p) x 432 (RX after, MX before, on X ancillas) | matches |
| [[72,12,6]] SI1000 2e-3 | DEPOLARIZE2(p) x 2,592 after CZ; DEPOLARIZE1(p/10) x 7,524 (H and idles); DEPOLARIZE1(2p) x 792 (resonator idle); X_ERROR(2p) x 504 (resets); X_ERROR(5p) x 504 (measurements) | matches |

One text error. REPORT.md ("What we ran") and points.py describe a "noiseless final data readout". The circuits have a noisy one. The last `M` on the data qubits (line 560 of `bb72_r6_Z_SD6_0.002.full.stim`) has `X_ERROR(0.002)` before it, and under SI1000 the 504 flips at 5p are 432 ancilla measurements plus 72 data measurements. That is what the spec prescribes, so the noise is right and the sentence is wrong. It matters only for comparisons with other papers.

## 3. Error bars and tests

- Per-shot 95% Wilson intervals mapped to per-round rates with `1-(1-P)^(1/r)`. The code (analyze.py `wilson`, `per_round`) is correct, and zero-failure rows report the Wilson upper bound (0 of 30,000 gives 2.1e-5 per round over 6 rounds, as tabled).
- Paired comparisons use the two-sided exact binomial test on discordant shots, which is the exact McNemar test. I recomputed several p-values (2 against 29 gives 4.6e-7, as reported).
- Missing. The paired ratios carry no interval. A ratio built from 8 and 35 failures has a wide one. An interval from the discordant counts, or a bootstrap over blocks, would let readers see that 0.23 at SD6 1e-3 and 0.27 at 2e-3 do not differ.

## 4. Decoder configuration

GARI-NMS. I read the C core (`gari_hbp_nodebug.c`) and the adapter call.
- Arguments line up with the C signature: random order 1, `hshape0 = m`, `dxshape0 = mx`, schedule 2 (bottom, then A, then B), early stopping on, `num_threads = 1`, ensemble 8 (24 or 48 for "GARI-NMS"), iteration-based selection, 400 iterations, alpha 0.9921875, abstract columns at LLR 0. These are the paper's data-file settings.
- `num_threads = 1` is passed explicitly and `OMP_NUM_THREADS=1` is set, so `time.thread_time()` captures all of GARI's CPU. The NUMA affinity block compiles to a no-op without `_GNU_SOURCE`.
- Every member runs on every shot. The selection keeps the lightest member among those with an iteration count at or below a running minimum, an upstream quirk that the adapter inherits unchanged.
- Early stopping checks only rows `[mx, m)`, the memory-basis detector rows. The X-type rows and the parity rows that tie abstract columns to real mechanisms are never checked. A converged GARI output is a valid correction of the memory-basis syndrome only. See issue 2 in section 7.

Relay-BP-5. gamma0 0.125, first leg 80 iterations, 300 legs of 60, stop after 5 solutions, F32. These are the 2506.01779 settings. The intervals are [-0.19, 0.26] for [[72,12,6]] (2605.20346) and [-0.24, 0.66] for gross, and the recorded settings in out/ match. No SI1000 interval exists, which the REPORT says.

Tesseract split. Short-beam preset (beam 15, beam climbing, no revisits, pqlimit 2e5, 16 index orders). Reasonable.

Weaker spots, none affecting the winner:
- BP-OSD-CS10 uses unnormalised min-sum (`ms_scaling_factor=1.0`). Most BB studies use a scaling of 0.625 to 0.9 or ldpc's adaptive setting (0). This may cost BP-OSD some accuracy.
- beam64 is the repo's `beam64_640iters` preset with `num_results=1`. The paper's headline beam result uses `beam64_32res_640iters` (32 results), which was not run, and the XYZ beam variant (2x better than XZ on [[90,8,10]] per the paper) was not run either.
- BP-LSD-0 with 30 iterations follows the literature.

## 5. Does the conclusion follow?

Yes, for what was measured. GARI-NMS-8 beats every split decoder by large, significant margins at [[72,12,6]] SD6 1e-3 to 3e-3, SI1000 1e-3 and 2e-3, the X-basis check and gross SD6 4e-3. It ties at p = 5e-4, where everyone fails on the same shots. GARI's margin over split Tesseract, the strongest split decoder (issue 1 below), is also large:

| Point | GARI vs split Tesseract, shared shots | Discordant | p |
|---|---|---|---|
| [[72]] SD6 1e-3 | 8 vs 37 (200,000) | 2 / 31 | 1e-7 |
| [[72]] SD6 2e-3 | 42 vs 131 (60,000) | 12 / 101 | 1e-18 |
| [[72]] SD6 3e-3, GARI-24 | 45 vs 118 (10,000) | 6 / 79 | 2e-17 |
| [[72]] SI1000 1e-3 | 47 vs 92 (60,000) | 14 / 59 | 1e-7 |
| [[72]] SI1000 2e-3 | 209 vs 484 (30,000) | 59 / 334 | 1e-47 |
| [[72]] SD6 2e-3, X basis | 14 vs 39 (20,000) | 9 / 34 | 2e-4 |
| gross SD6 4e-3 | 7 vs 21 (4,000) | 5 / 19 | 7e-3 |

GARI-8 against the paper's ensembles, on shared shots: 2 vs 4 (SD6 1e-3), 42 vs 41 (SD6 2e-3), 11 vs 14 (SI1000 1e-3, 48 members), 209 vs 211 (SI1000 2e-3). The claim that 8 members suffice holds.

The joint references support the mechanism. Split Tesseract fails on 131 of 60,000 shots and joint Tesseract on 14, so the remaining gain is in joint decoding and not in a better split search.

Two qualifiers belong in the conclusion. First, "best at Monte Carlo speed" means best of the tested set. GARI is the only cheap joint decoder in the comparison. XYZ Relay-BP ran only as a 5-solution reference at 0.34 s per shot. XYZ Relay-BP-1, Relay-BP on GARI's rewired matrix (the telescoping decoder's middle stage) and XYZ beam search are the obvious cheap joint rivals, and none was run. Second, on gross the ranking rests on one point (SD6 4e-3, 9 vs 55). At p <= 2e-3 GARI-8 saw 2,000 shots with no failure, so nothing is known there beyond "no worse than an upper bound".

## 6. Independent re-run with new seeds

I sampled new shots from the benchmark's own `.full.stim` circuits with seeds 20261025, 20261026 and 20261027. The benchmark's seeds are 15-digit hashes, so these shots are new. Then I decoded every shot with GARI-NMS-8 and Relay-BP-5, built through the benchmark's own `decoders2.RelayDec` and `gari_adapter.GariDec` so that the configuration under test is unchanged. The run was one process at nice 19 on hertz (PID 1322213, exited). It used one thread for 2,010 s of wall time and 2,009 s of CPU. The script is review1_work/rerun.py, the per-shot results are review1_work/*_s2026102?_c*.npz, and the log is review1_work/rerun.log.

Block failures, per-round rate with 95% Wilson interval, and the benchmark's value for comparison:

| Point | Shots | GARI-NMS-8 | Relay-BP-5 | Ratio (discordant, p) | Benchmark ratio | CPU ms GARI-8 / Relay-5 |
|---|---|---|---|---|---|---|
| [[72]] SD6 2e-3 Z | 40,000 | 18, 7.5e-5 [4.8e-5, 1.2e-4] | 96, 4.0e-4 [3.3e-4, 4.9e-4] | 0.19 (6 / 84, 1e-18) | 0.27 (42 / 157) | 11.8 / 5.4 |
| [[72]] SI1000 2e-3 Z | 10,000 | 77, 1.3e-3 [1.0e-3, 1.6e-3] | 199, 3.3e-3 [2.9e-3, 3.8e-3] | 0.39 (16 / 138, 2e-25) | 0.39 (209 / 534) | 20.2 / 18.8 |
| [[72]] SD6 1e-3 Z | 100,000 | 6, 1.0e-5 [4.6e-6, 2.2e-5] | 17, 2.8e-5 [1.8e-5, 4.5e-5] | 0.35 (3 / 14, 0.013) | 0.23 (8 / 35) | 7.0 / 2.1 |

Logical-0 failures: 5 vs 47 (SD6 2e-3), 34 vs 89 (SI1000 2e-3), 1 vs 9 (SD6 1e-3).

Every rate falls inside or overlaps the benchmark's interval at the same point. Relay-BP-5 lands almost exactly on the benchmark's rates (4.0e-4 against 4.2e-4, 3.3e-3 against 3.1e-3, 2.8e-5 against 2.9e-5). GARI-8 came out a little better than in the benchmark at SD6 2e-3 (18 of 40,000 against 42 of 60,000, a two-sided p of about 0.14 for that difference) and a little worse at SD6 1e-3 (6 of 100,000 against 8 of 200,000). Neither difference is significant. The ratios scatter around 0.2 to 0.4 as the benchmark's do, and every one is significant. CPU times were lower on hertz today than in the benchmark (load about 2 on 4 cores). Per call, GARI-8 cost 2.2 times Relay-BP-5 at SD6 2e-3 (3.1 times in the benchmark) and about the same at SI1000 2e-3.

## 7. Issues

No major issues. Minor issues, each with the fix:

1. "Relay-BP-5, the best split decoder" is wrong. Split Tesseract beats Relay-BP-5 on shared shots at [[72,12,6]] SD6 2e-3 (215 vs 252 on 100,000, discordant 30 / 67, p = 2e-4), SD6 3e-3 (0.83, p = 1e-6), SI1000 2e-3 (0.90, p = 1e-7) and gross SD6 4e-3 (21 vs 36 on 4,000, p = 4e-3), at about the same CPU on [[72,12,6]] (5.3 vs 5.8 ms at SD6 2e-3). Fix: call Relay-BP-5 the reference split decoder, name split Tesseract as the most accurate one, and quote GARI's ratio to both (table in section 5).
2. "One joint call covers both sectors" is false for this code. GARI's early stopping checks only the memory-basis rows, so the X part of the solution is not checked against the X-type syndrome and is not a valid correction of the other sector. The X-basis run needed a second call with the roles swapped. With two calls, a two-sector shot at [[72,12,6]] SD6 2e-3 costs about 36 ms against 11.6 ms for Relay-BP-5, about 3.1 times, not the 1.6 times in the REPORT's cost section. Fix: drop the one-call claim and the 1.6x figure, or change the stopping rule to check all detector rows and re-measure both accuracy and cost. The ranking does not change.
3. "Relay-BP-5 already sits at the exact split-DEM most likely error" is overstated. The ILP decoded only 80 of 480 union shots under a 60 s cap, and failed on 20 of them. Split Tesseract removes a significant 15% of Relay-BP-5's failures at [[72,12,6]] SD6 2e-3 and 42% on gross at 4e-3, so "at most 17%" holds for [[72,12,6]] only. Fix: say Relay-BP-5 is close to the split MLE on [[72,12,6]] and not on gross. The joint-decoding argument stands on the 131 vs 14 split-against-joint Tesseract comparison, which does not need the ILP.
4. The joint reference totals have no error bar. They assume no failures outside the union U, based on 0 failures in 300 sampled shots. The 95% upper bound on the failure fraction outside U is 3/300 = 1%, which allows up to about 600 failures among the 59,520 non-union shots. Fix: state the bound, or decode about 3,000 sampled shots (bound 0.1%, about 60 shots). The 14 and 29 are probably close, but the table currently presents them as exact.
5. REPORT.md and points.py say the final data readout is noiseless. It is noisy, as the spec requires (section 2). Fix the sentence.
6. The paired ratios need intervals (section 3).
7. Untested competitors and settings (sections 4 and 5): no cheap joint rival to GARI, beam64 without its 32-result setting, BP-OSD with unnormalised min-sum. Fix: state in the conclusion that GARI is the best of the tested decoders, and list XYZ Relay-BP-1 and Relay-BP on the GARI graph as the next runs.
8. Gross at p <= 2e-3 is unmeasured for GARI-8 (2,000 shots, no failures). The REPORT says so. The summary should carry the same caveat next to the gross claim.
