# CC_NOTES (Claude Code on the physics lab nodes)

## Oct 19 2026, 07:35 PDT. Setup on the physics lab nodes

Where we run. The UC Davis physics lab desktops behind physauth. There is no scheduler and no module system, and IT posts no compute policy for these machines. Today two nodes accept our key, hertz (4 cores, 31 GB) and glaser (3 free cores, 31 GB). Ten more refuse the key after a reinstall, and three are down. Our jobs run at nice 10 on idle cores only.

BASE is `@QCAT_ROOT@` on the shared home. The `/nfs` path exists on every node, while `/home/sohan100` is missing on hertz. The laptop keeps an unmodified copy in `Summer 2026 Project/handoff/qcat`.

We set up BASE as follows:

1. We made 36 read-only files owner-writable (R8C_confirm `pir`, `data/hist` and `data/cult`, R12R `pir/s8fR5` and `pir/s8fR25`). The path rewrite has to edit them, and the handoff test ran as root, which ignores file modes.
2. The nodes lack `python3-venv`, so we made the venv with `python3.12 -m venv --without-pip` and installed pip with `get-pip.py`.
3. `PY=/usr/bin/python3.12 bash setup_handoff.sh` on glaser rewrote 610 files, built both engines with g++ 13.3 (zero mode clean) and installed numpy 2.5.4, stim 1.16.0 and pymatching 2.4.0.

The four final boards match HANDOFF.md exactly:

| setting | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ |
|---|---|---|---|
| SI1000 $10^{-3}$ | 0.4300 (k24) | 0.3906 (k6) | 0.3555 (k2) |
| SD6 $10^{-3}$ | 0.4356 (k15) | 0.3499 (k3) | 0.2881 (k1) |
| SI1000 $5\times10^{-4}$ | 0.6998 (k53) | 0.6939 (k15) | 0.6530 (k4) |
| SD6 $5\times10^{-4}$ | 0.7231 (k56) | 0.6853 (k11) | 0.6743 (k4) |

How chunks run. `studies/ORCH/cc/cc_run.py DESIGN SEED` runs `rcloop.sh` for one seed with the venv active. It then checks for the growth record, the rcest record, the SF-row growth record and the "rchoF done" line in `R12R_rtcorr/out/rcrun.log`. We need that check because `rcloop.sh` exits 0 even when a stage fails. `studies/ORCH/cc/cc_mkjobs.py` writes one job file per seed into `BASE/jobs/queue` and refuses any seed below 130101 or already listed in `studies/ORCH/cc/seeds.txt`. The qcat queue worker (`worker_cluster.py`) runs the jobs, one per core.

Design keys, with the settings of HANDOFF.md:

| key | setting | circuit | tag, q, flip |
|---|---|---|---|
| sd6RA5 | SD6 $5\times10^{-4}$ | `R12R_rtcorr/pir/s8fP2IRA/s8frx_SD6_0.0005.pir` | s8frx, 2.1e-05, none |
| siR25 | SI1000 $5\times10^{-4}$ | `R12R_rtcorr/pir/s10qR25/s10qrx_SI1000_0.0005.pir` | s10qrx, 7e-06, x |
| sd6I3 | SD6 $10^{-3}$ | `R12R_rtcorr/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir` | s8frx, 9e-05, none |
| siP3 | SI1000 $10^{-3}$ | `R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.pir` | s10qcrx, 1.4e-05, x |

Seed blocks, 150 seeds (30M attempts) per design, never reused:

| key | seeds |
|---|---|
| sd6RA5 | 130101-130250 |
| siR25 | 130251-130400 |
| sd6I3 | 130401-130550 (reserved) |
| siP3 | 130551-130700 (reserved) |

Run folders are `studies/R12R_rtcorr/out/cc/<key>` (growth in `<key>f`) and `studies/R12R_rtcorr/out/cc/<key>_hoF`.

Boards. The board scripts named in HANDOFF.md write fixed file names (`assemble5.sh` writes `data/hist_R2_5.json`, `board5.sh` writes `data/sd6/hist_<tag>_<rule>.json`). We run copies with new folder and output names, so the handoff's final board files stay as they are.

Pilot. Seeds 130101 (sd6RA5) and 130251 (siR25) run on hertz from 07:30 PDT, to measure time, memory and disk per chunk before we queue the pools.

## Oct 19 2026, 07:40 PDT. Doubled paths repaired, pilots requeued

Both pilots failed within a minute with `ModuleNotFoundError: No module named 'post'`, and `cc_run.py` marked them failed. The cause was ours. The first setup run stopped at the read-only files after it had rewritten part of `root/` and `data/`, and the second run rewrote those files again. A second pass turns `@QCAT_ROOT@/src/protosim` inside an already rewritten path into `BASE/root` + `BASE/src/protosim`, and the same for `@QCAT_ROOT@/src/shared`. The setup script also does this in a single pass to any file that held a laptop path `C:/qcat/src/...`.

We repaired it as follows:

1. In every text file under `root/` and `data/` (the extensions the setup script rewrites), we replaced `BASE/root` + `BASE/root/` with `BASE/root/`. That fixed 361 files, among them `R12R_rtcorr/code/rcpatch.py`, whose `sys.path` entry for the protosim package was doubled.
2. No doubled path is left in a source file. Two stale `.pyc` caches still hold one, and Python recompiles them because their sources changed.
3. The four boards do not depend on these paths, so the setup check above stands.

The engine stage of both pilots had finished correctly (sd6RA5: 182,397 base rows and 17,603 flagged rows of 200k), and `rcrun.sh` skips stages whose outputs exist. We requeued both pilot jobs with the same seeds at 07:39 PDT.

## Oct 19 2026, 07:55 PDT. Pilots pass, pools of 100 chunks per design launched

The two pilots had a second leftover of the doubled-path failure. In the first attempt `rchoF.sh` built the SF-row file `u/<stem>.jsonl`, failed on the import, and then gzipped that file as its last step. On the rerun, t60s needed the plain file, so `u/<stem>.t60s.npz` was missing, which the SF0 boards need. We restored the plain file with `gunzip -k` (the `.gz` stays) and reran both pilots. Every finished stage was skipped. `cc_run.py` now also requires `u/<stem>.t60s.npz` before it marks a chunk done. A chunk that runs clean from the start never meets this, because t60s runs before the gzip.

One-chunk pilot boards, per attempt, SF0 capped at 53 dB, against the final boards:

| pilot | Ymax | $Y$ at $10^{-5}$ | final board |
|---|---|---|---|
| sd6RA5, seed 130101 (PIG0, one-check cap 33 dB) | 0.7572 | 0.7226 (k1) | Ymax 0.7558, 0.7231 (k56) |
| siR25, seed 130251 | 0.7189 | 0.6962 (k1) | Ymax 0.7180, 0.6998 (k53) |

Per chunk on these nodes: sd6RA5 about 5 minutes and siR25 about 11 minutes on one core, peak memory about 1.3 GB. Disk is about 48 MB per chunk as the file server stores it. The server compresses on its own (72 MB of SD6 run folder takes 23 MB), so gzip would save only a few MB per chunk, and we leave every record as the pipeline writes it.

Disk sets the pool size for now. The shared home has 16 GB free. We queued 100 chunks per design (20M new attempts each, about 9.6 GB), which leaves about 6 GB, as follows:

1. sd6RA5: seeds 130101-130200 (pilot included).
2. siR25: seeds 130251-130350 (pilot included).
3. Seeds 130201-130250 and 130351-130400 stay reserved for these designs if space allows.

Workers, one job per core at nice 10 (labrun runs 20261019-073013 on hertz with 4 threads, 20261019-075018 on glaser with 3):

    labrun -n 1 -H NODE -C BASE -- env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 BASE/venv/bin/python /nfs/home/sohan100/LBL/qcat/worker_cluster.py run --home BASE --code BASE --threads N --idle-exit 1800

Boards, with the venv active on a node:

    ONECAP_DB=33 bash studies/ORCH/cc/board5_cc.sh sd6RA5 studies/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json
    bash studies/ORCH/cc/assemble5_cc.sh siR25 studies/R12R_rtcorr/data/histSF0c53_R2_5.json

The second argument adds a pooled view with the earlier 6.0M held-out of each design. The new pool alone is the primary row.

## Oct 19 2026, 08:45 PDT. Sweep in p: decisions and a verified builder

Sohan asked for a sweep of the physical error rate over $10^{-6}\le p\le10^{-1}$, both noise models. We fixed the following before any sweep data exists:

1. Grid: 16 points, $p\in\{10^{-6}, 10^{-5}, 3\times10^{-5}, 10^{-4}, 2\times10^{-4}, 3\times10^{-4}, 5\times10^{-4}, 7\times10^{-4}, 10^{-3}, 1.5\times10^{-3}, 2\times10^{-3}, 3\times10^{-3}, 5\times10^{-3}, 10^{-2}, 3\times10^{-2}, 10^{-1}\}$. Where failures are too rare to count (below about $3\times10^{-4}$), we report 90% limits.
2. Designs: the RC family (the $5\times10^{-4}$ final designs, SD6 RC-A with the one-check cap and SI1000 RC-2) and the no-RC family (the $10^{-3}$ final designs) both run from $2\times10^{-4}$ to $3\times10^{-3}$, so the crossover between them comes from data. Below that range only the RC family runs, above it only the no-RC family.
3. Caps: the SF0 cap stays at 53 dB everywhere. The one-check cap of RC-A follows its definition, $-10\log_{10}p$ dB (33 dB at $5\times10^{-4}$).
4. Checks: zero mode, the single-fault census, random pairs, targeted copy-catalyst pairs and the stuck-copy search at every grid point for every circuit, before any held-out chunk there.
5. The decoder prior $q$ (`lam_soft`, the probability that the catalyst's $\lambda$ verdict is wrong) is tuned on training seeds at each $p$. We first check that the method recovers the tuned values of the final designs ($7\times10^{-6}$ and $1.4\times10^{-5}$ for SI1000, $2.1\times10^{-5}$ and $9\times10^{-5}$ for SD6 at $5\times10^{-4}$ and $10^{-3}$).
6. Cultivation (GSJ's sampler) runs at every grid point, $d_1=3$ and 5, both noise models. Batch 1 already holds samples at $10^{-4}$, $3\times10^{-4}$, $5\times10^{-4}$ and $2\times10^{-3}$.
7. The $5\times10^{-4}$ pools finish first. Sweep checks queue behind them.

Disk. At Sohan's request we removed `~/qudits` (22 GB, mostly the June run Run-q1000003-si1000-rounds-d, not under version control). The shared home now has 36 GB free.

Builder. `studies/ORCH/cc/sweep/build_sweep.py <SD6|SI1000> <p>` builds both families at any $p$ into `studies/ORCH/cc/sweep/pir`, following R12R's `mks8f.py` and `mks10sd6.py` and R8C's `mk10c.py`, as follows:

1. SD6: `build8` s8f with the knobs of `pir/s8fP2IRA`, then `rt_outer.py`, `retagPI.py` and PC give family sd6P. `mkrc.py` with the full Z table (mode A at the first four pass cycles, mode U at the fifth) gives family sd6RA.
2. SI1000: `build10` s10q under the global rule with the knobs of R11Y `pir/s10qP2`, then `rt_outer.py` and PC give family siP. `mkrc.py` with the two-check Z table at all five pass cycles gives family siR2.

`build_sweep.py verify` rebuilds the four final circuits at their own $p$ and compares them with the handoff's. All four match in every file (75 files each). The comparison ignores comment lines in circuits (R11Y's `s10qP2` carries one hand-written comment above its PC line), the build path that `protocol.json` records, and logs. The first verify run, before that rule, sits in `studies/ORCH/cc/sweep/attempts/verify_1`.

## Oct 19 2026, 10:15 PDT. Boards at about 50 chunks per design ($5\times10^{-4}$)

Per attempt, growth into $11\times11$, SF0 rows capped at 53 dB, tie-safe cuts, 90% Poisson limits. SD6 uses PIG0 with the one-check cap at 33 dB (RC-A design). "New" is our pool alone (seeds from 130101). "Pooled" adds the earlier 6.0M held-out of each design (R12R).

| setting | pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|---|
| SD6 | new, 53 chunks, 10.6M | 0.7230 (k100, P90 1.5e-5) | 0.6844 (k26, P90 4.7e-6) | 0.6469 (k8, P90 1.9e-6) | 2962 / 3129 / 3310 |
| SD6 | pooled, 16.6M | 0.7230 (k157, P90 1.5e-5) | 0.6850 (k40, P90 4.3e-6) | 0.6469 (k10, P90 1.4e-6) | 2962 / 3126 / 3310 |
| SD6 cultivation $d_1=3$ | uniform, 82.7M | 0.7126 (k633) | 0.6752 (k206) | 0.6424 (k68) | 7364 / 7771 / 8168 |
| SI1000 | new, 52 chunks, 10.4M | 0.7000 (k89, P90 1.4e-5) | 0.6955 (k26, P90 4.7e-6) | 0.6853 (k9, P90 2.0e-6) | 3301 / 3323 / 3372 |
| SI1000 | pooled, 16.4M | 0.6999 (k142, P90 1.4e-5) | 0.6947 (k41, P90 4.4e-6) | 0.6624 (k11, P90 1.5e-6) | 3301 / 3326 / 3488 |
| SI1000 cultivation $d_1=3$ | SI1000, 80.1M | 0.6971 (k681) | 0.6710 (k166) | 0.6373 (k88) | 7278 / 7561 / 7961 |

$P$ at cultivation's yields, conditional binomial test (one-sided, ours lower), pooled:

| setting | at cultivation's $10^{-5}$ yield | at its $3\times10^{-6}$ yield | at its $10^{-6}$ yield |
|---|---|---|---|
| SD6 | $Y=0.7126$: 5.1e-6 (k74) vs 1.08e-5, $p=9\times10^{-15}$ | $Y=0.6752$: 1.5e-6 (k20) vs 3.0e-6, $p=5\times10^{-4}$ | $Y=0.6424$: 5.9e-7 (k8) vs 8.3e-7, $p=0.09$ |
| SI1000 | $Y=0.6971$: 4.8e-6 (k68) vs 1.0e-5, $p=10^{-13}$ | $Y=0.6710$: 1.1e-6 (k15) vs 3.2e-6, $p=4\times10^{-7}$ | $Y=0.6373$: 1.7e-7 (k2) vs 1.0e-6, $p=10^{-5}$ |

What the larger pools show, as follows:

1. Both designs keep all three wins on point estimates. At cultivation's own yields our $P$ is lower in five of the six rows with $p\le5\times10^{-4}$. The sixth, SD6 at $Y=0.6424$, is not significant ($p=0.09$).
2. The SD6 $10^{-6}$ row fell from 0.6743 (R12R's 6.0M) to 0.6469. It stays above cultivation's 0.6424, but the margin is now 0.0045.
3. On our own target rows P90 is still 1.4 to 1.5 times the target. That ratio is built into the yield-at-target rows, since the cut sits where the central $P$ equals the target. A row where P90 itself meets the target needs its own scorer, which we will add for the final boards.
4. Restart-folded view: cultivation folds to 0.7860 / 0.7448 / 0.7086 (SD6) and 0.7553 / 0.7270 / 0.6905 (SI1000). Ours are 0.7391 / 0.7003 / 0.6613 (SD6) and unchanged for SI1000, so we still lose all three rows in that view.

Board files: `studies/ORCH/cc/board_sd6RA5_PIG0.txt`, `hist_sd6RA5_PIG0_SF0c53*.json`, `histSF0c53_siR25*.json`.

## Oct 19 2026, 12:45 PDT. Final boards of the $5\times10^{-4}$ pools, 100 chunks per design

The pools finished at 12:17 with 200 of 200 chunks done and no failures (SD6 seeds 130101-130200, SI1000 seeds 130251-130350). We built the boards on hertz with `board5_cc.sh` and `score_now.sh` (log in `cc/final_boards.log`). The 50-chunk files are kept in `cc/board50`.

Per attempt, growth into $11\times11$, SF0 rows capped at 53 dB, tie-safe cuts, 90% Poisson limits. "New" is our pool alone. "Pooled" adds R12R's 6.0M held-out of each design.

| setting | pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|---|
| SD6 | new, 100 chunks, 20.0M | 0.7228 (k188, P90 1.4e-5) | 0.6844 (k48, P90 4.2e-6) | 0.6468 (k12, P90 1.4e-6) | 2963 / 3129 / 3311 |
| SD6 | pooled, 26.0M | 0.7229 (k244, P90 1.4e-5) | 0.6847 (k62, P90 4.1e-6) | 0.6733 (k21, P90 1.6e-6) | 2962 / 3128 / 3181 |
| SD6 cultivation $d_1=3$ | uniform, 82.7M | 0.7126 (k633) | 0.6752 (k206) | 0.6424 (k68) | 7364 / 7771 / 8168 |
| SD6 cultivation $d_1=5$ | uniform, 10.4M | 0.2269 (k32) | 0.2266 (k11) | 0.2264 (k2) | 11472 / 11484 / 11493 |
| SI1000 | new, 100 chunks, 20.0M | 0.6999 (k175, P90 1.4e-5) | 0.6955 (k50, P90 4.3e-6) | 0.6852 (k18, P90 1.8e-6) | 3301 / 3322 / 3372 |
| SI1000 | pooled, 26.0M | 0.6999 (k227, P90 1.4e-5) | 0.6954 (k66, P90 4.3e-6) | 0.6649 (k22, P90 1.7e-6) | 3301 / 3323 / 3475 |
| SI1000 cultivation $d_1=3$ | SI1000, 80.1M | 0.6971 (k681) | 0.6710 (k166) | 0.6373 (k88) | 7278 / 7561 / 7961 |
| SI1000 cultivation $d_1=5$ | SI1000, 11.8M | 0.1863 (k23) | 0.1855 (k3) | 0.1855 (k3) | 11838 / 11892 / 11892 |

$P$ at cultivation's yields against $d_1=3$, conditional binomial test (one-sided, ours lower):

| setting | pool | at its $10^{-5}$ yield | at its $3\times10^{-6}$ yield | at its $10^{-6}$ yield |
|---|---|---|---|---|
| SD6 | new | $Y=0.7126$: 5.5e-6 (k93) vs 1.08e-5, $p=7\times10^{-16}$ | $Y=0.6752$: 1.35e-6 (k22) vs 2.97e-6, $p=4\times10^{-5}$ | $Y=0.6424$: 6.0e-7 (k10) vs 8.3e-7, $p=0.085$ |
| SD6 | pooled | 5.4e-6 (k119), $p=7\times10^{-20}$ | 1.30e-6 (k27), $p=1.6\times10^{-6}$ | 5.2e-7 (k11), $p=0.021$ |
| SI1000 | new | $Y=0.6971$: 4.1e-6 (k71) vs 1.00e-5, $p=7\times10^{-20}$ | $Y=0.6710$: 8.6e-7 (k15) vs 3.18e-6, $p=9\times10^{-10}$ | $Y=0.6373$: 2.6e-7 (k4) vs 1.0e-6, $p=1.6\times10^{-5}$ |
| SI1000 | pooled | 4.4e-6 (k100), $p=10^{-21}$ | 1.09e-6 (k24), $p=8\times10^{-10}$ | 2.4e-7 (k5), $p=10^{-6}$ |

Restart-folded view: SD6 ours 0.7389 / 0.6997 / 0.6612 (new) and 0.7390 / 0.6999 / 0.6882 (pooled) against cultivation 0.7860 / 0.7448 / 0.7086. SI1000 ours does not move (no preparation aborts) against 0.7553 / 0.7270 / 0.6905.

What the final pools show, as follows:

1. Per attempt we keep all six yield rows at $5\times10^{-4}$, alone and pooled.
2. At cultivation's own yields our $P$ is lower in eleven of the twelve tests with $p\le0.021$. The twelfth, SD6 alone at $Y=0.6424$, gives $p=0.085$. Pooled it gives $p=0.021$.
3. The $10^{-6}$ yield rows move between the two views (SD6 0.6468 alone and 0.6733 pooled, SI1000 0.6852 and 0.6649). Our $P$ stays close to $10^{-6}$ over a range of $Y$, so a few failures move the last bin with $P\le10^{-6}$ a long way. The matched-yield test does not have this problem, and we read the $10^{-6}$ comparison from it.
4. P90 on our target rows is 1.4 to 1.8 times the target. Cultivation's is 1.1 to 2.0 times.
5. Volume per output is 2.2 to 2.6 times lower than cultivation $d_1=3$.
6. In the restart-folded view we still lose all three rows for both noise models. This does not change with more statistics.

Figures in `cc/figs` of the laptop copy (`plot_cc.py`, PNG and PDF): `yield_vs_infidelity`, `yield_vs_infidelity_folded` and `vs_p_sketch`. They are computed from the same hist bins as `score8c.py`, and `numbers.txt` repeats the board rows. No cultivation curve file at $10^{-3}$ came with the handoff, so at $10^{-3}$ cultivation appears as its reported cuts (R9V, R10A). The cultivation runs of the sweep in $p$ will give curves there.

## Oct 19 2026, 22:45 PDT. Pools at $10^{-3}$ launched, reserved $5\times10^{-4}$ seeds queued behind them

One-chunk pilots passed: sd6I3 seed 130401 in 5.9 min and siP3 seed 130551 in 23.7 min, each about 53 MB on disk. `cc_mkjobs.py` takes an optional fifth argument START (default 2000000000) for the first number of the job names, so a later batch waits behind an earlier one. The old file is kept as `cc_mkjobs.py.orig_20261019`.

Queued, in the order the workers take them, as follows:

1. sd6I3: seeds 130401-130550 (150 chunks, pilot included), interleaved with
2. siP3: seeds 130551-130700 (150 chunks, pilot included).
3. Behind them (START 2100000000): sd6RA5 seeds 130201-130250 and siR25 seeds 130351-130400, 50 more chunks each.

Workers: labrun 20261019-224325 on hertz (4 threads) and 20261019-224442 on glaser (3 threads). About 5300 core-minutes in all, so about 13 hours on 7 threads. The 398 chunks need about 21 GB of the 28 GB free.

## Oct 20 2026, 02:30 PDT. SD6 board at $10^{-3}$, 50 chunks (sd6I3)

PIG0 + PC + SF0, q 9e-05, per attempt, growth into $11\times11$, SF0 rows capped at 53 dB, tie-safe cuts, 90% Poisson limits. Built with `board5_cc.sh sd6I3` and scored with `score10.py 'grow:ZM+C'` (log in `cc/board_sd6I3_50.log`). "Pooled" adds the final held-out of HANDOFF.md (3.2M, `hist_ho1e3_PIG0_SF0c53.json`).

| pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| new, 50 chunks, 10.0M | 0.4297 (k49, P90 1.4e-5) | 0.3293 (k11, P90 5.0e-6) | 0.2753 (k3, P90 2.4e-6) | 4200 / 5480 / 6555 |
| pooled, 13.2M | 0.4315 (k65, P90 1.35e-5) | 0.3372 (k15, P90 4.8e-6) | 0.2755 (k4, P90 2.2e-6) | 4183 / 5353 / 6551 |
| old final, 3.2M | 0.4356 (k15) | 0.3499 (k3) | 0.2881 (k1) | 4144 / 5160 / 6265 |
| cultivation $d_1=3$ (reported) | 0.395 | none | none | |

$P$ at cultivation's yield $Y=0.395$ (its $10^{-5}$ cut, so its $P$ there is at most $10^{-5}$): new $6.1\times10^{-6}$ (k29, P90 $9.4\times10^{-6}$), pooled $5.9\times10^{-6}$ (k36, P90 $8.6\times10^{-6}$). At $Y=0.300$, where R9V puts cultivation's lowest $P$ at $3.2\times10^{-6}$, ours pooled is $1.45\times10^{-6}$ (k7, P90 $3.0\times10^{-6}$).

Restart-folded view, pooled: 0.4519 / 0.3531 / 0.2885 against cultivation's folded 0.481 / none / none.

What the larger pool shows, as follows:

1. The $3\times10^{-6}$ and $10^{-6}$ rows fell from 0.3499 and 0.2881 to 0.3372 and 0.2755. The old rows rested on k3 and k1, so this is the small-sample estimate settling, as we expected.
2. We keep all three rows. Cultivation reaches only $10^{-5}$, at 0.395, against our 0.4315.
3. At cultivation's $10^{-5}$ yield our 90% limit, $8.6\times10^{-6}$, is below $10^{-5}$.
4. In the restart-folded view we lose $10^{-5}$ (0.4519 against 0.481) and keep the other two, which cultivation does not reach.
5. Unchanged: there is no cultivation curve file at $10^{-3}$, so we cannot run the conditional binomial test here.

`cc/assemble3_cc.sh` (SI1000 $10^{-3}$ board, from R12R's `assemble3.sh` the way `assemble5_cc.sh` came from `assemble5.sh`, for the PC + SF0 design) is written and passes `bash -n`. It runs when siP3 reaches 50 chunks.

## Oct 20 2026, 02:50 PDT. SI1000 board at $10^{-3}$, 50 chunks (siP3)

PC + SF0, q 1.4e-05, flip x, per attempt, growth into $11\times11$, SF0 rows capped at 53 dB, tie-safe cuts, 90% Poisson limits. Built with the new `cc/assemble3_cc.sh siP3` and scored with `score10.py 'grow:ZM+C'` and `score8c.py` (log in `cc/board_siP3_50.log`). "Pooled" adds the final held-out of HANDOFF.md (5.0M, `histSF0cap53_P_1e3.json`). The design has no preparation aborts, so the restart-folded yields equal the plain ones.

| pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| new, 50 chunks, 10.0M | 0.4263 (k48, P90 1.4e-5) | 0.3963 (k14, P90 5.1e-6) | 0.3497 (k4, P90 2.3e-6) | 4699 / 5056 / 5729 |
| pooled, 15.0M | 0.4285 (k72, P90 1.3e-5) | 0.3933 (k21, P90 4.8e-6) | 0.3498 (k6, P90 2.0e-6) | 4676 / 5094 / 5728 |
| old final, 5.0M | 0.4300 (k24) | 0.3906 (k6) | 0.3555 (k2) | |
| cultivation $d_1=3$ (reported) | 0.411 | 0.292 | none | |
| cultivation, restart-folded | 0.483 | 0.342 | none | |

$P$ at cultivation's yields (its reported cuts, so its $P$ there is at most the target), as follows:

1. At $Y=0.411$ (its $10^{-5}$ cut): new $6.1\times10^{-6}$ (k28, P90 $8.8\times10^{-6}$), pooled $5.3\times10^{-6}$ (k37, P90 $7.5\times10^{-6}$).
2. At $Y=0.292$ (its $3\times10^{-6}$ cut): new $3.4\times10^{-7}$ (k1, P90 $1.3\times10^{-6}$), pooled $2.3\times10^{-7}$ (k1, P90 $8.9\times10^{-7}$).

What the larger pool shows, as follows:

1. The rows hold. Pooled they are 0.4285 / 0.3933 / 0.3498 against the old 0.4300 / 0.3906 / 0.3555, so the old small-k rows were close.
2. We keep all three rows. At both of cultivation's cuts our 90% limit is below its target, by a factor of 1.3 at $10^{-5}$ and 3.4 at $3\times10^{-6}$.
3. In the restart-folded view we lose $10^{-5}$ (0.4285 against 0.483) and keep $3\times10^{-6}$ (0.3933 against 0.342) and $10^{-6}$, which cultivation does not reach.

## Oct 20 2026, 10:30 PDT. Final SD6 board at $10^{-3}$, 150 chunks (sd6I3)

Same settings and commands as the 50-chunk board (log in `cc/board_sd6I3_150.log`). The 50-chunk files are kept in `cc/board_sd6I3_50_20261020`.

| pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| new, 150 chunks, 30.0M | 0.4335 (k147, P90 1.26e-5) | 0.3602 (k37, P90 4.3e-6) | 0.2955 (k10, P90 1.7e-6) | 4164 / 5011 / 6107 |
| pooled, 33.2M | 0.4344 (k163, P90 1.25e-5) | 0.3602 (k41, P90 4.2e-6) | 0.2956 (k12, P90 1.8e-6) | 4156 / 5011 / 6107 |
| new at 50 chunks, 10.0M | 0.4297 (k49) | 0.3293 (k11) | 0.2753 (k3) | |
| old final, 3.2M | 0.4356 (k15) | 0.3499 (k3) | 0.2881 (k1) | |
| cultivation $d_1=3$ (reported) | 0.395 | none | none | |

$P$ at cultivation's yield $Y=0.395$: pooled $4.6\times10^{-6}$ (k71, P90 $6.3\times10^{-6}$). At $Y=0.300$, where R9V puts cultivation's lowest $P$ at $3.2\times10^{-6}$, ours pooled is $1.15\times10^{-6}$ (k14, P90 $2.0\times10^{-6}$).

Restart-folded view, pooled: 0.4549 / 0.3773 / 0.3096 against cultivation's folded 0.481 / none / none.

What the final pool shows, as follows:

1. The rows at $3\times10^{-6}$ and $10^{-6}$ went back up from the 50-chunk board (0.3372 and 0.2755) to 0.3602 and 0.2956, close to the old final rows. We wrote at 50 chunks that the old rows had settled lower. With three times the data that reading was wrong, and the old rows hold.
2. We keep all three rows. Cultivation reaches only $10^{-5}$, at 0.395, against our 0.4344.
3. At cultivation's $10^{-5}$ yield our 90% limit is $6.3\times10^{-6}$. At $Y=0.300$ our 90% limit, $2.0\times10^{-6}$, is below cultivation's best $P$ anywhere on its curve.
4. In the restart-folded view we lose $10^{-5}$ (0.4549 against 0.481) and keep the other two.

## Oct 20 2026, 10:40 PDT. Final SI1000 board at $10^{-3}$, 150 chunks (siP3)

Same settings and command as the 50-chunk board (log in `cc/board_siP3_150.log`). The 50-chunk files are kept in `cc/board_siP3_50_20261020`. No preparation aborts, so the restart-folded yields equal the plain ones.

| pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|
| new, 150 chunks, 30.0M | 0.4275 (k146, P90 1.27e-5) | 0.3932 (k42, P90 4.4e-6) | 0.3367 (k12, P90 1.8e-6) | 4687 / 5095 / 5951 |
| pooled, 35.0M | 0.4286 (k171, P90 1.26e-5) | 0.3920 (k49, P90 4.3e-6) | 0.3441 (k15, P90 1.8e-6) | 4674 / 5111 / 5823 |
| old final, 5.0M | 0.4300 (k24) | 0.3906 (k6) | 0.3555 (k2) | |
| cultivation $d_1=3$ (reported) | 0.411 | 0.292 | none | |
| cultivation, restart-folded | 0.483 | 0.342 | none | |

$P$ at cultivation's yields, pooled, as follows:

1. At $Y=0.411$ (its $10^{-5}$ cut): $5.1\times10^{-6}$ (k86, P90 $6.9\times10^{-6}$).
2. At $Y=0.292$ (its $3\times10^{-6}$ cut): $6.1\times10^{-7}$ (k7, P90 $1.15\times10^{-6}$).

What the final pool shows, as follows:

1. The $10^{-5}$ and $3\times10^{-6}$ rows match the old final board. The $10^{-6}$ row moved from 0.3555 (k2) to 0.3441 (k15).
2. We keep all three rows. At cultivation's two cuts our 90% limit is below its target, by a factor of 1.45 at $10^{-5}$ and 2.6 at $3\times10^{-6}$.
3. In the restart-folded view we lose $10^{-5}$ (0.4286 against 0.483) and keep $3\times10^{-6}$ (0.3920 against 0.342) and $10^{-6}$.

## Oct 20 2026, 12:40 PDT. Final boards at $5\times10^{-4}$, 150 chunks per design, and the run's end

The run finished at 12:10 with 600 of 600 chunks done and no failures. We built the two boards on hertz (logs `cc/board_sd6RA5_150.log` and `cc/board_siR25_150.log`). The 100-chunk files are kept in `cc/board_sd6RA5_100_20261019` and `cc/board_siR25_100_20261019`.

| setting | pool | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out |
|---|---|---|---|---|---|
| SD6 | new, 150 chunks, 30.0M | 0.7229 (k275, P90 1.4e-5) | 0.6847 (k71, P90 4.0e-6) | 0.6739 (k24, P90 1.6e-6) | 2962 / 3127 / 3178 |
| SD6 | pooled, 36.0M | 0.7229 (k332, P90 1.4e-5) | 0.6849 (k85, P90 4.0e-6) | 0.6740 (k29, P90 1.5e-6) | 2962 / 3127 / 3177 |
| SD6 cultivation $d_1=3$ | uniform, 82.7M | 0.7126 (k633) | 0.6752 (k206) | 0.6424 (k68) | 7364 / 7771 / 8168 |
| SI1000 | new, 150 chunks, 30.0M | 0.7000 (k260, P90 1.3e-5) | 0.6955 (k76, P90 4.2e-6) | 0.6858 (k27, P90 1.7e-6) | 3301 / 3322 / 3369 |
| SI1000 | pooled, 36.0M | 0.6999 (k314, P90 1.3e-5) | 0.6953 (k91, P90 4.2e-6) | 0.6846 (k32, P90 1.6e-6) | 3301 / 3323 / 3375 |
| SI1000 cultivation $d_1=3$ | SI1000, 80.1M | 0.6971 (k681) | 0.6710 (k166) | 0.6373 (k88) | 7278 / 7561 / 7961 |

$P$ at cultivation's yields against $d_1=3$, conditional binomial test (one-sided, ours lower):

| setting | pool | at its $10^{-5}$ yield | at its $3\times10^{-6}$ yield | at its $10^{-6}$ yield |
|---|---|---|---|---|
| SD6 | new | $Y=0.7126$: 5.3e-6 (k134) vs 1.08e-5, $p=5\times10^{-23}$ | $Y=0.6752$: 1.05e-6 (k26) vs 2.97e-6, $p=6\times10^{-9}$ | $Y=0.6424$: 4.0e-7 (k10) vs 8.3e-7, $p=0.0026$ |
| SD6 | pooled | 5.2e-6 (k160), $p=2\times10^{-26}$ | 1.06e-6 (k31), $p=4\times10^{-10}$ | 3.8e-7 (k11), $p=6\times10^{-4}$ |
| SI1000 | new | $Y=0.6971$: 4.2e-6 (k109) vs 1.00e-5, $p=3\times10^{-26}$ | $Y=0.6710$: 7.4e-7 (k20) vs 3.18e-6, $p=2\times10^{-14}$ | $Y=0.6373$: 3.1e-7 (k8) vs 1.0e-6, $p=4\times10^{-6}$ |
| SI1000 | pooled | 4.4e-6 (k138), $p=10^{-27}$ | 9.2e-7 (k29), $p=5\times10^{-14}$ | 2.9e-7 (k9), $p=3\times10^{-7}$ |

Restart-folded view, pooled: SD6 0.7390 / 0.7001 / 0.6890 against 0.7860 / 0.7448 / 0.7086. SI1000 0.6999 / 0.6953 / 0.6846 against 0.7553 / 0.7270 / 0.6905.

What the final pools show, as follows:

1. We keep all six yield rows, alone and pooled.
2. All twelve matched-yield tests now give $p\le0.0026$. The weak spot of the 100-chunk board, SD6 alone at $Y=0.6424$ ($p=0.085$), is now $p=0.0026$ alone and $6\times10^{-4}$ pooled.
3. The $10^{-6}$ rows agree between our pool alone and pooled (SD6 0.6739 and 0.6740, SI1000 0.6858 and 0.6846). At 100 chunks they differed by up to 0.027.
4. Volume per output is 2.2 to 2.6 times lower than cultivation $d_1=3$.
5. In the restart-folded view we still lose all three rows for both noise models.

Graphs updated with every final pool, as follows: `cc/figs/yield_vs_infidelity`, `yield_vs_infidelity_folded` and `vs_p_sketch` (PNG and PDF). `plot_cc.py` now pools the $10^{-3}$ CC pools with HANDOFF.md's final hists (the earlier version is kept as `plot_cc_v1.py`). `numbers.txt` matches all four boards row for row.

## Oct 20 2026, 20:15 PDT. Sweep in p: tools, circuits at all 16 points, validation of the q rule started

Sohan chose the training-based q rule. The tools are in `studies/ORCH/cc/sweep`, as follows:

1. `swplan.py` holds the grid, the families per $p$, the q grid, the target and the rule. Every other sweep script reads it.
2. `swrun.py <train|ho> <family> <p> <seed> <q,q,...>` runs one chunk with R12R's `rcloop.sh`. The engine runs once, in the folder of the first q, and the other q folders link to its output, so all q values see the same noise samples. Run folders are `R12R_rtcorr/out/sw/<mode>/<family>_<p>/q<q>`.
3. `swboard.sh <mode> <family> <p> <q>` builds the hist the way the final boards do (PIG0 and, for sd6RA, the one-check cap at $-10\log_{10}p$ dB, or rchist for SI1000, then SF0 rows capped at 53 dB).
4. `qtune.py <family> <p>` scores each q and applies the rule.
5. `sw_mkjobs.py <train|ho> <family> <p> <count>` queues jobs (names from 2300000000) and keeps the ledgers `seeds_train.txt` (from 140001) and `seeds_ho.txt` (from 150001). A held-out job needs `checks/<family>_<p>.ok`.

The q rule, fixed before any training data, as follows:

1. $q_0(p)$ scales the family's tuned q linearly with $p$.
2. Each training chunk is decoded at $q_0\times\{1/4, 1/2, 1, 2, 4\}$.
3. The score of a q is the yield per attempt at $P\le T(p)$, with $T=10^{-5}$ for $5\times10^{-4}\le p\le10^{-3}$, $10^{-5}(p/5\times10^{-4})^2$ below and $10^{-5}(p/10^{-3})^2$ above.
4. The best score wins if its cut keeps at least 10 failures. Otherwise the data cannot tell the q values apart and we keep $q_0$. A winner at the grid edge gets one more q a factor 2 beyond.

Circuits: `build_sweep.py` built all 64 folders (four families at 16 values of $p$, 75 files each) on hertz in 20 seconds (`sweep/build_all.log`).

Validation, running: 5 training chunks each (seeds 140001-140020) for siP at $10^{-3}$, siR2 at $5\times10^{-4}$, sd6P at $10^{-3}$ and sd6RA at $5\times10^{-4}$, each decoded at five q. The rule passes if it picks a q within a factor 2 of the tuned value. Workers: labrun 20261020-201148 (hertz, 4 threads) and 20261020-201154 (glaser, 3 threads).

Disk. One training chunk at five q takes about 170 MB. The validation needs about 3.4 GB of the 7.6 GB free. The rest of the training (44 design points) needs about 36 GB and a coarse sweep of 5 chunks per point about 10 GB more, so space must be made first. We wait for Sohan on this.

Figures against $p$. Sohan wants figures like the earlier code-set figure: output infidelity, yield and qudit-rounds per output against $p$, one panel set per noise model, ours against cultivation $d_1=3$ and 5. Below about $3\times10^{-4}$ the targets cannot be sampled, so the low-$p$ points need stratified runs with exactly 2 and 3 faults (R12R `t1strat.sh`), scaled by $p^2$ and $p^3$. The 2-fault stratum is the random-pairs check.

## Oct 20 2026, 20:50 PDT. Disk: the finished pools go into compressed archives, then to the laptop

Sohan asked us to compress everything that can be moved, keep it on the cluster if it fits, and otherwise move it to the laptop compressed. What we found, as follows:

1. The four finished pools (`R12R_rtcorr/out/cc/<design>`, `<design>f`, `<design>_hoF`, 600 chunks) take 30 GB on disk. Each chunk also keeps about 35 growth checkpoints (`*.ckp.b*.npz`, 13 MB) that the boards do not read.
2. On one chunk, `zstd -15` gives 26.8 MB in 16 s on one core, `xz -9` 24.3 MB in 48 s on two, against 49 MB on disk now. We use `zstd -15`. The best ratio is only 10% better and takes three times as long.
3. `@QCAT_ARCHIVE@/cc_pools/compress_pools.sh` (glaser, nice 19) packs each of the 12 folders into one `.tar.zst`. It writes an md5 manifest of the originals, checks every file inside the tarball against it, and removes the original only when all match. Restore with `cd R12R_rtcorr/out/cc && zstd -dc <archive> | tar -xf -`.
4. The SF-row folders hardly shrink (1006 MB to 932 MB, their records are already gzipped). The run folders should halve. We expect about 17 GB of archives and about 20 GB free, short of the 45 GB the training and sweep need. So the archives move to the laptop, to `C:\Users\Sohan XPS17\qcat_archive\cc_pools` (outside OneDrive), with md5 checked on both ends before the cluster copies go.

The boards and hist summaries in `studies/ORCH/cc` stay on the cluster. A board rebuild from raw chunks needs a restore first.

## Oct 21 2026, 00:20 PDT. Validation of the q rule: q does not move the score at the final designs' own p

Five training chunks (1M attempts, seeds 140001-140020) per design, each decoded at $q_0\times\{1/4, 1/2, 1, 2, 4\}$ on the same engine samples, scored with `swboard.sh` and `qtune.py` (results in `sweep/qtune/`). Yield per attempt at $P\le10^{-5}$, SF0 cap 53 dB:

| design | $q_0$ | $q_0/4$ | $q_0/2$ | $q_0$ | $2q_0$ | $4q_0$ | failures at the cut | pick |
|---|---|---|---|---|---|---|---|---|
| sd6RA, $5\times10^{-4}$ | $2.1\times10^{-5}$ | 0.7207 | 0.7207 | 0.7207 | 0.7207 | 0.7207 | 8 at every q | $q_0$, undecided |
| siR2, $5\times10^{-4}$ | $7\times10^{-6}$ | 0.7026 | 0.7026 | 0.7026 | 0.7026 | 0.7026 | 9 at every q | $q_0$, undecided |
| sd6P, $10^{-3}$ | $9\times10^{-5}$ | 0.4367 | 0.4365 | 0.4357 | 0.4349 | 0.4381 | 5 at every q | $q_0$, undecided |
| siP, $10^{-3}$ | $1.4\times10^{-5}$ | 0.4334 | 0.4334 | 0.4333 | 0.4332 | 0.4330 | 4 at every q | $q_0$, undecided |

What the validation shows, as follows:

1. The rule passes in the narrow sense: it keeps the tuned value at all four designs.
2. q does not move the score. Over a factor 16 the yield at $10^{-5}$ is the same to four digits for the two RC designs and changes by at most 0.003 for the two no-RC designs, well inside the noise of 4 to 9 failures. We checked that q is applied: the pass-acceptance, pass and growth outputs differ at every q (md5). It changes scores of states far from the cut, not which states pass it.
3. With 1M training attempts the cut keeps only 4 to 9 failures, below the rule's minimum of 10, so no training run of this size can choose q here.
4. Cost: in a training chunk the engine takes about 1.5 minutes and each q decode 4.5 (sd6RA, sd6P), 11.6 (siR2) or about 27 (siP) minutes, so five q cost about five chunks.

We suggest dropping the tuning and using $q_0(p)$, the tuned value scaled linearly with $p$, at every point. That is the rule's own fallback, and the validation gives no sign that a different q would change any board. It saves about 80 core-hours. We wait for Sohan before queueing more training.

## Oct 21 2026, 02:20 PDT. The finished pools are archived, with a verified copy on the laptop

All 12 pool folders of `R12R_rtcorr/out/cc` are now zstd tarballs in `@QCAT_ARCHIVE@/cc_pools`. For every folder the md5 of every file inside the tarball matched the original before the original was removed (`compress.log`). Sizes on disk, as follows:

| folder | before | archive |
|---|---|---|
| sd6RA5, siR25, sd6I3, siP3 (run) | 3452, 3529, 4603, 4788 MB | 1053, 1118, 1351, 1474 MB |
| ...f (growth) | 2580, 2708, 1916, 1958 MB | 1839, 2025, 1534, 1595 MB |
| ..._hoF (SF rows) | 1006, 994, 1355, 1293 MB | 932, 931, 1290, 1240 MB |

In all, 30.2 GB became 16.4 GB, and the shared home has 18 GB free. A full copy of the archive folder (tarballs, md5 manifests, checks and scripts) is on the laptop at `C:\Users\Sohan XPS17\qcat_archive\cc_pools`, outside OneDrive. The md5 of all 12 tarballs matches between the cluster and the laptop.

We keep the cluster copies for now. Sohan asked to keep the data on the cluster if it fits, and whether it fits depends on the q decision. Without the q training the coarse sweep needs about 10 GB, which fits. With it, the cluster copies have to go, which is safe now that the laptop copy is verified.

Restore one folder: `cd @QCAT_ROOT@/studies/R12R_rtcorr/out/cc && zstd -dc @QCAT_ARCHIVE@/cc_pools/<folder>.tar.zst | tar -xf -` (from the laptop copy, scp the tarball back first).

## Oct 21 2026, 03:35 PDT. q training at the other 44 points started, run by a driver on hertz

Sohan kept the training-based tuning. The pool tarballs on the cluster were removed (the laptop copy matched by md5, note in `archive/cc_pools/WHERE_ARE_THE_TARBALLS.txt`), and the shared home has 36 GB free.

Cost, corrected: the validation showed that the decode, not the engine, sets the time (4.5 minutes per q for SD6 at $10^{-3}$, up to 27 for siP). Five q at 44 points would take about 200 core-hours, not the 80 we first guessed.

Shortcut, added to `swplan.py` before any of the 44 points ran: each point is first decoded at $q_0$ only. The other four q follow only if the $q_0$ cut keeps at least 5 failures (half the rule's minimum of 10). The validation saw equal failure counts at every q on the same samples, so below 5 no q can reach 10 and the rule's answer is $q_0$ anyway. This saves most of the cost below about $5\times10^{-4}$, where $T(p)$ is small.

`sweep/swdrive.py` walks each point through these steps, as follows:

1. Queue the $q_0$ pass, 5 training chunks (at most 6 points in flight, and only with at least 6 GB free).
2. Build the $q_0$ hist and apply the gate.
3. If the gate passes, queue the other four q on the same seeds, then build the hists and run `qtune.py`.
4. A winner at the edge of the grid gets one more q, a factor 2 beyond it.
5. Pack the point's training folders into `@QCAT_ARCHIVE@/sw_train/<family>_<p>.tar.zst`, check every file's md5 inside it, and only then remove the folders. The hists in `sweep/hist/train` and the picks in `sweep/qtune` stay.

Points run in order: the band $2\times10^{-4}\le p\le3\times10^{-3}$ outward from $7\times10^{-4}$, then high $p$, then low $p$. State per point in `sweep/state`, log in `sweep/swdrive.log`. `sweep/swdrive_loop.sh` runs a pass every 10 minutes on hertz until `state/ALLDONE`. Workers: labrun 20261021-033225 (hertz, 4 threads) and 20261021-033253 (glaser, 3), idle exit after an hour.

## Oct 21 2026, 08:30 PDT. q training: the first 8 new points

Training on 1M attempts per point, $T=10^{-5}$ at all eight. Yield per attempt at $P\le T$ for $q_0\times\{1/4,1/2,1,2,4\}$, and the failures at the cut:

| family | $p$ | $q_0$ | yields over the five q | failures | pick |
|---|---|---|---|---|---|
| sd6P | $5\times10^{-4}$ | $4.5\times10^{-5}$ | 0.6938 at every q | 9 | $q_0$, undecided |
| siP | $5\times10^{-4}$ | $7\times10^{-6}$ | 0.6898 at every q | 7 to 8 | $q_0$, undecided |
| sd6P | $7\times10^{-4}$ | $6.3\times10^{-5}$ | 0.5891 to 0.5899 | 7 | $q_0$, undecided |
| sd6RA | $7\times10^{-4}$ | $2.94\times10^{-5}$ | 0.5819 to 0.5823 | 6 | $q_0$, undecided |
| siP | $7\times10^{-4}$ | $9.8\times10^{-6}$ | 0.5768 to 0.5769 | 7 | $q_0$, undecided |
| siR2 | $7\times10^{-4}$ | $9.8\times10^{-6}$ | 0.5894 to 0.5897 | 6 | $q_0$, undecided |
| sd6RA | $10^{-3}$ | $4.2\times10^{-5}$ | 0.4334 to 0.4358 | 5 | $q_0$, undecided |
| siR2 | $10^{-3}$ | $1.4\times10^{-5}$ | 0.4492 at $q_0$ only | 4 | $q_0$, gated |

What the first eight show, as follows:

1. The validation result holds. Over a factor 16 in q the yield at the cut moves by at most 0.0024, and the failure count does not change.
2. No point keeps 10 failures at its cut, so the rule keeps $q_0$ at all eight.
3. siR2 at $10^{-3}$ is the first point the gate stopped (4 failures at the $q_0$ cut), so its other four q were not decoded.

## Oct 21 2026, 13:10 PDT. q training: the next 8 points

Training on 1M attempts per point. Yield per attempt at $P\le T(p)$ over the q decoded, and the failures at the cut:

| family | $p$ | $T$ | $q_0$ | q decoded | yields | failures | pick |
|---|---|---|---|---|---|---|---|
| sd6P | $1.5\times10^{-3}$ | $2.25\times10^{-5}$ | $1.35\times10^{-4}$ | 5 | 0.2370 to 0.2491 | 6 to 7 | $q_0$, undecided |
| sd6RA | $1.5\times10^{-3}$ | $2.25\times10^{-5}$ | $6.3\times10^{-5}$ | 5 | 0.2395 to 0.2416 | 6 | $q_0$, undecided |
| siP | $1.5\times10^{-3}$ | $2.25\times10^{-5}$ | $2.1\times10^{-5}$ | $q_0$ only | 0.1838 | 4 | $q_0$, gated |
| sd6P | $2\times10^{-3}$ | $4\times10^{-5}$ | $1.8\times10^{-4}$ | $q_0$ only | 0.1059 | 4 | $q_0$, gated |
| sd6P | $3\times10^{-4}$ | $3.6\times10^{-6}$ | $2.7\times10^{-5}$ | $q_0$ only | 0.8288 | 2 | $q_0$, gated |
| sd6RA | $3\times10^{-4}$ | $3.6\times10^{-6}$ | $1.26\times10^{-5}$ | $q_0$ only | 0.8281 | 3 | $q_0$, gated |
| siP | $3\times10^{-4}$ | $3.6\times10^{-6}$ | $4.2\times10^{-6}$ | $q_0$ only | 0.8155 | 3 | $q_0$, gated |
| siR2 | $3\times10^{-4}$ | $3.6\times10^{-6}$ | $4.2\times10^{-6}$ | $q_0$ only | 0.8241 | 3 | $q_0$, gated |

What these eight show, as follows:

1. Every pick is again $q_0$. The gate stopped six of the eight, as expected below $5\times10^{-4}$, where $T$ is small, and at $1.5\times10^{-3}$ and above, where the yield at $T$ falls fast.
2. sd6P at $1.5\times10^{-3}$ is the first point where q moves the yield by more than 0.003 (0.012 over a factor 16), still with 6 to 7 failures at the cut, so the training cannot rank it.
3. The decode slows sharply with $p$. A siP chunk took about 4 hours at $1.5\times10^{-3}$ against 27 minutes at $10^{-3}$, so the points above $2\times10^{-3}$ will set the schedule.

## Oct 22 2026, 00:15 PDT. Sweep narrowed: no-RC design only, $q_0$ only, $10^{-5}\le p\le10^{-2}$, cultivation at every point

Sohan saw the preliminary figures against $p$ and decided the following, as follows:

1. The RC family barely helps (its curves sit on the no-RC curves from $2\times10^{-4}$ to $2\times10^{-3}$), so the rest of the sweep runs the no-RC design only, both noise models.
2. The q tuning stops. All 27 points tuned so far kept $q_0$. From now on every point runs at $q_0(p)$ only.
3. The grid is $p\in\{10^{-5}, 3\times10^{-5}, 10^{-4}, 2\times10^{-4}, 3\times10^{-4}, 5\times10^{-4}, 7\times10^{-4}, 10^{-3}, 1.5\times10^{-3}, 2\times10^{-3}, 3\times10^{-3}, 5\times10^{-3}, 10^{-2}\}$, like the earlier code-set figure. We dropped $10^{-6}$, $3\times10^{-2}$ and $10^{-1}$.
4. 1M attempts per point for our design.

Since $q_0$ is now fixed by rule and was never chosen from the data, the training chunks decoded at $q_0$ are fair samples of the protocol at that $p$. They count as the 1M attempts per point. The no-RC points from $2\times10^{-4}$ to $2\times10^{-3}$ are therefore already done.

Changes on the cluster, as follows:

1. `swplan.py`: grid, families and `GATE_K` (now $10^9$, so no point decodes extra q). The old grid is kept as `P_GRID_OCT20`. The driver reads it on its next pass.
2. The 8 queued RC jobs moved to `jobs/held_rc_20261022`. Two sd6RA $3\times10^{-3}$ jobs that had just started were stopped by their exact PIDs (four processes each). The two siR2 $2\times10^{-3}$ chunks, 10 hours in, run to the end.
3. Cultivation: `sweep/cultrun.py` runs R5C's exact-T sampler with GSJ's source on the path, and `sweep/cult_mkjobs.py` queues 55-minute chunks (seeds from 160001, ledger `seeds_cult.txt`, outputs in `sweep/cult`). A 90-second test gave 1,790 attempts per second at $10^{-3}$ and 6,930 at $5\times10^{-3}$ (SI1000, $d_1=3$). We queued 70 chunks: three of $d_1=3$ and two of $d_1=5$, both noise models, at $2\times10^{-4}$, $7\times10^{-4}$, $10^{-3}$, $1.5\times10^{-3}$, $3\times10^{-3}$, $5\times10^{-3}$ and $10^{-2}$, ahead of our slow high-$p$ chunks.
4. Batch 1's cultivation samples at $10^{-4}$ and $3\times10^{-4}$ (48 files) are unpacked into `sweep/cult/batch1`. R8C's curves cover $5\times10^{-4}$ and $2\times10^{-3}$.

Still open: the points $10^{-5}$ and $3\times10^{-5}$, where neither side can be sampled at the interesting infidelities. They need an extrapolation (fault-order runs for our design, and a fit or the same approach for cultivation).

## Oct 22 2026, 01:20 PDT. Grid extended to $10^{-7}$, and our design is past threshold from $2\times10^{-2}$

Sohan asked for points down to $10^{-7}$ and up to $10^{-1}$. What we did, as follows:

1. Circuits at $10^{-7}$, $3\times10^{-7}$, $3\times10^{-6}$, $2\times10^{-2}$ and $5\times10^{-2}$ built with `build_sweep.py` (the others already existed). `swplan.P_GRID` now starts at $10^{-7}$: 17 values of $p$ per noise model up to $10^{-2}$, 34 points. Below about $10^{-4}$ the 1M attempts give yield and volume, and the infidelity there needs an extrapolation.
2. Cultivation at the low end: one 55-minute chunk each of $d_1=3$ and $d_1=5$, both noise models, at $10^{-7}$, $3\times10^{-7}$, $10^{-6}$, $3\times10^{-6}$, $10^{-5}$ and $3\times10^{-5}$ (24 chunks). Also one each at $2\times10^{-2}$, $3\times10^{-2}$, $5\times10^{-2}$ and $10^{-1}$ (16 chunks).
3. Our design at high $p$, measured with 20,000-attempt chunks (`sweep/high_p_acceptance_20261022.txt`). Share of attempts that pass the protocol's own flags:

| $p$ | SD6 | SI1000 |
|---|---|---|
| $10^{-2}$ | 0.162 | 0.136 |
| $2\times10^{-2}$ | 0.027 | 0.041 |
| $3\times10^{-2}$ | 0.005 | 0.023 |
| $5\times10^{-2}$ | 0 | 0.017 |
| $10^{-1}$ | 0 | not run |

From $2\times10^{-2}$ on, none of those unflagged attempts passes the catalyst acceptance, and the decoder stops with a division by zero because it has no accepted state to fit. Our yield there is below $1/20000$, so the protocol is above its threshold. We run no full chunks above $10^{-2}$ and mark that region as above threshold in the figures.

$p$ is the two-qudit gate error in both noise models. In SD6 every operation has error $p$. In SI1000 one-qudit gates and idles have $p/10$, resets $2p$, measurements $5p$, and idles next to a measurement or reset get an extra $2p$.

## Oct 24 2026, 18:00 PDT. The sweep in $p$ is done, for our design and for cultivation

The driver logged ALL POINTS DONE on Oct 22 at 23:03. All 34 points of ours (no-RC design, $q_0$, 1M attempts each, $10^{-7}\le p\le10^{-2}$) are done, and their training folders are packed in `archive/sw_train` with every md5 matching. Cultivation finished 66 of its 68 folders. We built a c3 curve for each of the 66 (`sweep/cult/c3_*.json`, 74 files with batch 1).

Three things went wrong on Oct 22 and were fixed, as follows:
1. The five sd6P chunks at $10^{-2}$ first failed at 14:36 because their output folder was missing when `swrun.py` started. This was an environment problem. The jobs were requeued (old results in `jobs/failed/requeued_20261022`) and then ran normally.
2. At $p=10^{-7}$ the hist step failed for both families with `KeyError: 'p_idx is not a file in the archive'`. Some chunks add no flagged row at that $p$, and their growth record then has no `p_*` arrays. `mkhistF_cap.py` now skips such a chunk (the original is kept as `mkhistF_cap.py.orig_20261022`). The test is in `sweep/attempts/fix_pidx_20261023`: rebuilding the sd6P $10^{-2}$ hist with the old and the new script gives the same file (`reg_live.json` and `reg_fixed.json`).
3. Both SI1000 cultivation chunks at $p=10^{-1}$ (seeds 160109 and 160110) stopped with a ZeroDivisionError where GSJ's desaturation sampler sets its edge weight (`_desaturation_sampler.py`, line 91). Cultivation is far past its threshold there, so we left them in `jobs/failed` and did not rerun them. SD6 cultivation at $10^{-1}$ ran and accepts nothing.

The figures (`cc/figs/vs_p_prelim_nocut` and `vs_p_prelim_targets`) now cover the whole grid. `fig_vs_p_prelim.py` now gives a curve with no accepted attempt a yield of 0 and no infidelity. What they show, as follows:
1. Infidelity with no extra cut. Ours is below cultivation $d_1=3$ from $10^{-4}$ to $10^{-3}$ in both noise models (SD6 at $10^{-4}$: $3.2\times10^{-6}$ against $1.4\times10^{-5}$), and the two meet near $1.5\times10^{-3}$. Cultivation $d_1=5$ is lower than ours by a factor 3 to 4.
2. Yield. Ours tracks $d_1=3$ at every $p$ (SD6 at $10^{-3}$: 0.48 against 0.54), and both are far above $d_1=5$ (0.05 at $10^{-3}$).
3. Volume. Ours is about 2500 qudit-rounds per output below $10^{-4}$ and 3750 at $10^{-3}$. Cultivation has volumes only at $5\times10^{-4}$ and $2\times10^{-3}$ (R8C), where ours is 2 to 2.5 times smaller than $d_1=3$.
4. Above $10^{-2}$ our design accepts nothing. Cultivation $d_1=3$ keeps $2.6\times10^{-3}$ of attempts at $10^{-2}$ with $P\approx0.5$, so both protocols are past threshold there.

Still open, as follows:
1. Below about $10^{-4}$, 1M attempts of ours keep no failure (SD6 up to $10^{-5}$, SI1000 up to $3\times10^{-5}$). Cultivation's single chunks at $3\times10^{-6}$ to $3\times10^{-5}$ keep one or two failures, so those points are noisy. To get infidelity there we need fault-order runs for both protocols or a fit from the lowest sampled points. Sohan to decide.
2. Cultivation volume at the new $p$ values needs the EV calculation R8C used.

The 20-minute check (cron job 41ac73ca) is stopped.

## Oct 24 2026, 19:00 PDT. Range fixed at $10^{-4}\le p\le10^{-2}$, and a plan for a BB version

Sohan fixed the range for everything we simulate or compare at $10^{-4}\le p\le10^{-2}$. What changed, as follows:
1. `swplan.py` keeps the Oct 22 grid as `P_GRID_OCT22` and sets `P_GRID` to the 11 values in range. The points outside
   it stay on disk, but no figure or comparison uses them.
2. `fig_vs_p_prelim.py` drops every point outside the range and puts its axis from $10^{-4}$ to $10^{-2}$.
3. In this range every point of ours keeps failures in its 1M attempts (3 at $10^{-4}$ for both noise models), so the
   question of how to get infidelity below $10^{-4}$ no longer applies.

Sohan also asked for a version of the protocol on bivariate bicycle codes. The plan is in `notes/BB_PLAN.md`. Its
main points, as follows:
1. The BB version keeps the qutrit catalyst and puts the magic state in a qubit BB code.
2. Set 2 (BB $[[42,6,6]]$) lost on yield because its pass and hand-off were post-selected strictly. The critical piece
   is a soft decoder for the BB pass.
3. Route A teleports our surface pass's output into the gross code. Route B runs the pass natively on
   $[[72,12,6]]$, then $[[90,8,10]]$ or $[[144,12,12]]$. Route C grows a small BB code into the gross code.

## Oct 25 2026. Cultivation volume at every $p$, the BB version made native, and a decoder study

Cultivation volume. The sweep's cultivation chunks used the plain sampler, which does not record where an attempt
stops, so only R8C's points at $5\times10^{-4}$ and $2\times10^{-3}$ had a volume. We ran R7V's volume sampler
(`studies/R7V_cultvol/code/run_cult_vol.py`, through `sweep/cultvol/cv_one.py`) at all 11 values of $p$, both noise models
and $d_1=3$ and 5, 400,000 attempts each, seeds 190001 to 190044 (`sweep/cultvol/seeds.txt`). `sweep/cultvol/ev.py`
computes the expected qudit-rounds per attempt as R8C did, $EV=\sum_r h_r v_r/(n\,t)$, and writes `ev.json`. The new
value at SD6 $d_1=3$, $5\times10^{-4}$ is 5245 against R8C's 5247. The figure now has a cultivation volume at every
point except $d_1=5$ at $10^{-2}$, which accepts nothing. Ours is below $d_1=3$ up to $2\times10^{-3}$ and above it from
$3\times10^{-3}$.

BB version. Sohan asked that the magic state be made inside the BB code and stay there, with no move between surface
and BB codes, the best decoder we can find, and growth only at the end. We stopped the route-A agent before it ran
anything and rewrote `notes/BB_PLAN.md` around a native BB pass. Two agents started the memory baseline
(`studies/BB/baseline`) and the decoder test on the set-2 pass (`studies/BB/soft2`). Both died on a network error on our
side. Their runs on the nodes kept going and their outputs stay in those folders.

Decoder study. A workflow searches the literature from three angles, has each claim checked against its paper by an
adversarial verifier, ranks the decoders with a reviewer and a correction loop, then installs the top ones in a
separate venv (`studies/BB/decoders/venv`, nothing goes into the main venv) and benchmarks them on our BB circuits, with
an independent reviewer who reruns points. Results go to `studies/BB/decoders`.

## Oct 25 2026, 07:30 PDT. Best decoder for BB codes under our circuit noise

The decoder workflow finished. It used 13 agents over about 21 hours. Three literature sweeps were checked claim by claim
against their papers, a reviewer forced two rounds of corrections on the ranking, and an independent reviewer reran
benchmark points before approving. Everything is in `studies/BB/decoders` (`REPORT.md`, `LITERATURE.md`, `REVIEW_1.md`,
`results.csv`, `paired.csv`). New decoders live only in `studies/BB/decoders/venv`, as follows:
1. relay-bp 0.2.2, built from the PyPI sdist.
2. tesseract-decoder, built from source because the PyPI wheel crashes on the nodes' Haswell CPUs.
3. GARI-NMS, its C core compiled, with our own Python adapter.
4. IonQ's beam search decoder. Its licence is CC BY-NC-SA 4.0, so it needs a check before any publication.

What we found, on the same shots of our $[[72,12,6]]$ and $[[144,12,12]]$ memory circuits under SD6 and SI1000, as
follows:
1. GARI-NMS with 8 members, decoding the full error model jointly, has 2.5 to 6 times fewer failures than Relay-BP-5,
   the best split decoder. On $[[72,12,6]]$ SD6 at $10^{-3}$ it fails 8 times against 35 on 200,000 shots. On the gross
   code at SD6 $4\times10^{-3}$ it fails 9 times against 55 on 8,000. It costs 2 to 5 times more CPU time per shot.
2. Joint Tesseract is the most accurate (14 failures against 42 and 157 on 60,000 shots at $2\times10^{-3}$) at about
   0.9 s per shot.
3. At $5\times10^{-4}$ on $[[72,12,6]]$ all decoders except BP+LSD tie. On the gross code at $p\le2\times10^{-3}$ almost
   nothing fails in $10^4$ shots, so those rows are bounds.
4. For post-selection the forced logical gap from Tesseract is by far the best score. Rejecting 1% of shots at SD6
   $2\times10^{-3}$ leaves 3 to 6 failures out of 60,000, from 82 for Relay-BP-5 alone. It is too slow for $10^6$ shots
   without a cheaper first stage.

Everything so far is a memory experiment. The next step is to decode the native BB pass with GARI-NMS-8 and score it
with the forced gap.

## Oct 26 2026, 09:45 PDT. A rule for how the code knobs move fidelity and yield (studies/LADDER)

Sohan asked for a protocol whose code parameters we can change with a clear way to tell whether a change raises or
lowers fidelity and yield, as $d_1$ does for cultivation. The full report is `studies/LADDER/REPORT.md`. We varied only the
code knobs of the current pass, without PC, PI, RC, PIG0, SF0 and growth, over seven design points: outer $5\times5$,
$7\times7$, $9\times9$ with the $3\times3$ catalyst, $7\times7$ with $3\times5$ and $5\times3$ catalysts in 3 or 5
control groups, and $5\times5$ with one extra catalyst cycle. What we found, as follows:

1. Yield. $Y_{\max}=e^{-Bp-Cp^2}$, with $B$ the rate-weighted count of single faults that reject, computed exactly by a
   census. $B$ is 635, 891 and 1021 for the $5\times5$, $7\times7$ and $9\times9$ outer codes with the $3\times3$
   catalyst under SD6, 1552 to 1698 with a 15-qutrit catalyst, and $+57$ for one extra catalyst cycle. Outer data cost
   no yield, and the catalyst carries about half of $B$. A reviewer confirmed $B$ by direct sampling at $10^{-5}$ to
   0.34%. Cultivation follows the same law with $B\approx620$ for $d_1=3$ and 2965 for $d_1=5$.
2. Fidelity. Per kept attempt $P(u)\approx\sum_cA_cp^{t_c}$ over the failure classes that pass a cut of $u$ fault
   units, with the floor $t_{\rm floor}=\min(d_X^{\rm cat},\,2+d_X^{\rm cat}-g_X,\,c,\,2d_Z^{\rm cat},\,d_{\rm out})$
   and the outer term $\lceil (d_{\rm out}+u)/2\rceil$ at moderate cuts. $c$ is the number of catalyst Z-check readouts
   in gate 2. The time-like tolerant catalyst rule forgives one deviation per check, so an X-type catalyst error made
   just before gate 2 needs only $c-1$ masks to measure $\bar Z$ unseen, which leaves $F=1/2$.
3. The ladder. Outer $5\times5\to7\times7$ moves the exponent at a cut of one fault unit from 2.62 to 3.85 and lowers
   $P$ at $10^{-3}$ 4 times, for $\Delta B=256$. $7\times7\to9\times9$ and $3\times3\to5\times3$ catalysts gain nothing,
   because the catalyst classes and $c=3$ cap them, while $B$ grows. One extra catalyst cycle on the $5\times5$ point,
   $c=2\to3$, removes the score-blind $F=1/2$ class: 31 failures against 3 at equal kept share and $u\ge2$, conditional
   probability $1.2\times10^{-5}$ under SD6 and $3.1\times10^{-6}$ under SI1000.
4. Exact checks. No single fault is kept and fails at any point. For $7\times7$, $3\times3$ under SD6, no failing pair
   scores 45 dB or more, the score-blind floor coefficient is at least 289 per $p^3$, and the six failures at $u\ge2$
   reduce to weight-3 catalyst sets and weight-5 and 6 outer sets. Three independent reviews checked the yield, the fits
   and the fault distances, and their corrections are in the report.
5. Our first hypothesis missed the readout term $c$ and predicted floors of 4 and 5 for the $5\times3$ catalyst. The
   true floor is 3 there. The cheapest predicted $t=4$ point is $7\times7$ with the $5\times3$ catalyst and one end
   cycle, which we have not simulated.

The BB decoder benchmark started at about 01:13 on Oct 25, after our workers. We kept 4 ladder cores on the nodes
until 05:36, above the agreed 1 per node, then cut back to one worker on hertz. Seeds are in `studies/LADDER/seeds.txt`.

## Oct 27 2026, 02:10 PDT. Native $[[72,12,6]]$ pass and its review (studies/BB/pass72)

We built step 4 of `BB_PLAN.md`. The magic state is made in logical qubit 0 of $[[72,12,6]]$, with $\bar Z$ on qubits
7, 8, 9, 10, 27 and 29, so $w=6$. The catalyst is $[[19,1,6]]_3$ with a Steane check after every layer. GARI-NMS-8
decodes the full error model jointly, and the Tesseract forced gap scores the shots behind a cheap first stage. The
report is `studies/BB/pass72/REPORT.md` and an independent review is `studies/BB/pass72/REVIEW.md`. What we found, as
follows:

1. The pass works but does not compete. At its loosest cut it keeps 0.181 and 0.033 of the attempts under SD6 at
   $5\times10^{-4}$ and $10^{-3}$, and 0.117 and 0.0125 under SI1000. The surface design keeps about 0.72 and 0.44
   under SD6 at $P\le10^{-5}$. $P$ at the loosest cut is $4.9\times10^{-4}$, $4.2\times10^{-3}$, $3.6\times10^{-4}$
   and $2.4\times10^{-3}$. The volume is $5\times10^4$ to $10^6$ qudit-rounds per output.
2. No single fault out of 921,256 under SD6 and 1,168,390 under SI1000 is kept and decoded wrong. The review reran SD6
   $10^{-3}$ with three new outcome draws per fault, 2.76 million shots, and none was wrong.
3. The fault distance is at most 4. An X on a column qubit just before its layer and another just after flip that
   layer's control with no detector. Doing this in both gates gives an accepted output with $\lambda=1$ and $F=1/4$.
   The review traced the same set on all four final surface circuits. There $d_X^{\rm cat}=3$ keeps the floor at 3 and
   the class adds only about $3p^4$. In pass72 it is 760 times larger, because column qubits idle up to 15 ticks
   unchecked next to their layers.
4. The LADDER floor becomes $\min(d_X^{\rm cat},\,2+d_X^{\rm cat}-g_X,\,c,\,d_Z^{\rm cat}+2,\,4,\,d_{\rm out})$. No
   measured LADDER number changes, but $t=5$ is out of reach in this family until some check reads the column qubit
   during its own layer. We added a correction note to `studies/LADDER/REPORT.md`.
5. The low yield is not fundamental to a BB outer code. A single-fault census gives $B=3424$ under SD6 and 4134 under
   SI1000, and the catalyst with its Steane factories carries 84 to 86% of it. The outer data qubits cost nothing in
   $B$. The review also refuted the report's reason for passing over the $5\times3$ catalyst. Its cheapest failing
   $\hat Z_L$ set costs $d_Z^{\rm cat}+2=5$ faults, so it keeps $d_{\rm eff}=4$.

The review ranks the yield fixes as follows, with estimates good to about 20% in $B$:

1. Swap in the $5\times3$ qutrit surface catalyst, with control groups of at most 3 qutrits and at least 4 catalyst
   readouts in gate 2. $B\approx2100$, so $Y\approx0.35$ and 0.12 under SD6 at $5\times10^{-4}$ and $10^{-3}$, at about
   a quarter of the volume.
2. If the catalyst stays, use a doubled check every second layer. $B\approx2400$, so $Y\approx0.30$ and 0.09.
3. Drop the outer round in the middle of each gate. Together with fix 1, $B\approx1600$ to 1750, so $Y\approx0.43$ and
   0.18.

For fidelity, running each column's layer right after an outer Z round on its checks would bring the four-fault class
back near its surface size. Seeds are in `studies/BB/pass72/seeds.txt` from 210001. No jobs are left on the nodes.

## Nov 17 2026, 14:20 PST. Fault-order (strat) runs below $10^{-4}$: tools, one loader fix, and the pilot at $10^{-5}$

Sohan reopened the range below $10^{-4}$ for our design and asked for fault-order runs, on the cluster only. In a
strat chunk every attempt has exactly $k$ faults in the pass (engine `strat` mode, locations drawn by rate odds), and
$P(p)=\sum_kP(k;p)s_k/\sum_kP(k;p)a_k$ with $P(k;p)$ exact from the circuit's rate list. Growth noise is sampled directly
inside every stratum, so only the pass is stratified. The tools, all in `sweep/strat`, as follows:

1. `stratrun.sh` and `stratloop.sh` are R12R's `rcrun.sh` and `rcloop.sh` with one change each: the engine runs
   `strat k=$STRAT_K` instead of `direct`, and the loop passes `$STRAT_SHOTS` attempts.
2. `stratrun.py <family> <p> <K> <seed> <shots>` runs one chunk at $q_0(p)$ into
   `R12R_rtcorr/out/sw/strat/k<K>/<family>_<p>/q<q0>`. Boards come from `swboard.sh strat/k<K> ...` and land in
   `sweep/hist/strat/k<K>`.
3. `strat_mkjobs.py` queues jobs with seeds from 600001 (ledger `seeds_strat.txt`). It checks the ten ledgers it names
   and every seed in a job file name. A walk of all of `data/` took hours on a slow NFS day, so the ledgers are named.
4. `stratscore.py <family> <p>` combines the strata. Test chunks (seeds 600001 and 600002, 2000 attempts each, in
   `out/sw/strat_test`) belong to no board.

Fix. A chunk with no fault has no C-recovered row, and the C stage then writes its record without rec arrays.
`R11Y_yield/code/stack10/r2i_table.py` now treats a missing `idx_rec` as zero recovered rows (the original is kept as
`r2i_table.py.orig_20261117`). Both $k=3$ boards rebuilt with the new loader are byte-identical to the old ones
(`sweep/attempts/fix_r2i_20261117`).

Pilot at $10^{-5}$, seeds 600003 to 600010, one chunk per stratum (20,000 attempts at $k=0$, 200,000 at $k=1$ to 3),
no extra cut (`sweep/strat/pilot_1e-5.txt`):

| stratum | $P(k)$ SD6 | kept | failures | $P(k)$ SI1000 | kept | failures |
|---|---|---|---|---|---|---|
| $k=0$ | 0.944 | 1.00000 | 0 | 0.930 | 1.00000 | 0 |
| $k=1$ | 0.0544 | 0.89626 | 0 | 0.0674 | 0.91253 | 0 |
| $k=2$ | $1.57\times10^{-3}$ | 0.79839 | 2 | $2.44\times10^{-3}$ | 0.82551 | 0 |
| $k=3$ | $3.0\times10^{-5}$ | 0.70769 | 16 | $5.9\times10^{-5}$ | 0.74625 | 5 |

What the pilot shows, as follows:
1. The stratified yield matches the direct sweep: 0.99403 against 0.99405 (SD6) and 0.99366 against 0.99355 (SI1000).
2. From counted failures, $P\approx1.6\times10^{-8}$ (SD6, mostly the two $k=2$ failures) and $1.3\times10^{-9}$ (SI1000,
   the five $k=3$ failures). The direct sweep at $10^{-5}$ gave only $P<2.3\times10^{-6}$.
3. The upper limit `stratscore.py` prints is not usable yet. Summing per-stratum Poisson limits lets the strata with
   no failure dominate ($k=0$ alone adds $1.1\times10^{-4}$). A $k=0$ attempt cannot fail in the pass, and the census
   found no failing single fault, so those strata need that argument instead of a sampling limit. Attempts with 4 or
   more faults (weight $4.4\times10^{-7}$ SD6, $1.1\times10^{-6}$ SI1000) are not run yet and bound the result.
4. A 200,000-attempt chunk took 15 to 17 minutes on one core for both noise models, with NFS slow that day.

Workers: one per node, as agreed (labrun 20261117-131957 on glaser and 20261117-132040 on hertz, idle exit 900 s).
Next: about $2\times10^6$ attempts at $k=2$ for each noise model, $k=4$ to 6 at every $p$, then $10^{-7}$ to $10^{-4}$
and the $2\times10^{-4}$ cross-check against the direct sweep.

## Dec 2 2026, 19:45 PST. Move to NERSC, and the strat campaign from $10^{-7}$ to $2\times10^{-4}$

Sohan moved the work to NERSC Perlmutter (project m4980) on Dec 1. The code is the public repo
github.com/Sohan100/qutrit-catalysed-magic-states. `scripts/install.sh` built the run tree at
`/global/cfs/cdirs/m4980/qcat/run`, and `tests/check_install.sh` passed there, with all four final boards matching to
the digit. The lab tree (`~/LBL`, `phys-lab-jobs`, `bin`; 137,994 files, 39.7 GB) and the laptop's `cc_pools` (11
tarballs) are in `/global/cfs/cdirs/m4980/qcat/archive`. A second rsync pass with checksums found no difference in the
lab copy, and every tarball matches its md5. One raw pool is gone: `sd6I3.tar.zst` (SD6 $10^{-3}$ held-out, seeds
130401 to 130550) was deleted from the cluster on Oct 21 and never reached the laptop. Its boards survive, and
`docs/data.md` says how to regenerate the chunks.

Campaign. 268 chunks on seeds 600011 to 600278, at $p\in\{10^{-7},10^{-6},10^{-5},3\times10^{-5},10^{-4},2\times10^{-4}\}$
for both families. Per $p$, as follows:
- $k=0$ gets 20,000 attempts and $k=1$ gets 200,000.
- $k=2$ gets $2\times10^6$ (SD6) or $4\times10^6$ (SI1000, because the pilot saw no SI1000 pair failure).
- $k=3$ gets 400,000, and $k=4$ to 6 get 100,000 each, with $k=7$ and 8 added at $2\times10^{-4}$.

Debug job 62468292 ran them on 3 nodes at 90 threads each in 12 minutes (0.75 node-hours), with no failed chunk.
`slurm/worker.sbatch` first started a worker on one node only, because `srun` got no task count. Workers on the other
two nodes went in as a second step of the same job two minutes later, and the script now passes
`--nodes`/`--ntasks` (commit fca4331). `strat/stratboards.sbatch` built the 74 boards in 1 minute 22 seconds.

`stratscore.py` changes. The weight of the strata not run came from $1-\sum_{k\le K}P(k)$, whose roundoff (about
$10^{-12}$) went negative at $10^{-7}$. It now sums $P(k>K)$ directly. The script also prints $P_{\rm hi}(k\ge2)$, the
sum of per-stratum 90% limits over $k\ge2$ plus the tail, and writes `hist/strat/score_<family>_<p>.json`.

Results, no extra cut. Strat $A$ and $P$, the $k\ge2$ limit, and the direct sweep (1M attempts) at the same $p$:

| family | $p$ | $A$ strat | $A$ direct | $P$ strat | $P_{\rm hi}(k\ge2)$ | $P$ direct (failures) |
|---|---|---|---|---|---|---|
| SD6 | $10^{-7}$ | 0.99994 | 0.99994 | $6.70\times10^{-12}$ | $8.76\times10^{-12}$ | $<2.3\times10^{-6}$ (0) |
| SD6 | $10^{-6}$ | 0.99940 | 0.99940 | $4.69\times10^{-10}$ | $6.63\times10^{-10}$ | $<2.3\times10^{-6}$ (0) |
| SD6 | $10^{-5}$ | 0.99396 | 0.99405 | $3.24\times10^{-8}$ | $5.12\times10^{-8}$ | $<2.3\times10^{-6}$ (0) |
| SD6 | $3\times10^{-5}$ | 0.98218 | 0.98203 | $2.59\times10^{-7}$ | $4.16\times10^{-7}$ | $1.02\times10^{-6}$ (1) |
| SD6 | $10^{-4}$ | 0.94119 | 0.94063 | $3.63\times10^{-6}$ | $8.42\times10^{-6}$ | $3.19\times10^{-6}$ (3) |
| SD6 | $2\times10^{-4}$ | 0.88373 | 0.88423 | $1.47\times10^{-5}$ | $2.79\times10^{-5}$ | $1.61\times10^{-5}$ (17) |
| SI1000 | $10^{-7}$ | 0.99994 | 0.99993 | $2.87\times10^{-12}$ | $3.89\times10^{-12}$ | $<2.3\times10^{-6}$ (0) |
| SI1000 | $10^{-6}$ | 0.99936 | 0.99939 | $2.68\times10^{-10}$ | $3.61\times10^{-10}$ | $<2.3\times10^{-6}$ (0) |
| SI1000 | $10^{-5}$ | 0.99356 | 0.99355 | $1.39\times10^{-8}$ | $2.18\times10^{-8}$ | $<2.3\times10^{-6}$ (0) |
| SI1000 | $3\times10^{-5}$ | 0.98077 | 0.98103 | $1.36\times10^{-7}$ | $2.24\times10^{-7}$ | $<2.4\times10^{-6}$ (0) |
| SI1000 | $10^{-4}$ | 0.93741 | 0.93709 | $1.51\times10^{-6}$ | $1.45\times10^{-5}$ | $2.40\times10^{-6}$ (3) |
| SI1000 | $2\times10^{-4}$ | 0.87569 | 0.87590 | $7.10\times10^{-6}$ | $3.78\times10^{-5}$ | $5.99\times10^{-6}$ (6) |

What the campaign shows, as follows:
1. Strat and direct agree. The yields differ by at most $5.6\times10^{-4}$ (SD6 at $10^{-4}$, about 1.7 standard
   errors combined). Where the direct sweep has failures, its $P$ falls within the Poisson spread of the strat value.
2. Below $10^{-5}$, $P$ is the $k=2$ stratum and goes as $p^2$ to within a factor 2. Figure `figs/vs_p_strat.png`
   draws it down to $10^{-7}$.
3. The $k=2$ failure rate is not flat in $p$. SD6 counted 92, 68, 50, 40, 50 and 57 failures in $2\times10^6$
   attempts from $10^{-7}$ to $2\times10^{-4}$. SI1000 counted 49, 45, 23, 29, 18 and 26 in $4\times10^6$. So $s_2$ at
   $10^{-7}$ and $10^{-6}$ is about twice its value at $10^{-5}$ and above, which puts the low-$p$ points a factor 1.9
   above the $p^2$ line through $10^{-4}$. Inside a stratum the pass faults are drawn the same way at every $p$, so
   something $p$-dependent downstream changes the outcome. The likeliest candidate is decoding at $q_0$, which scales
   with $p$ (t60t, the pass stage and growth all take $q$). Growth noise at $p$ is the other one. Not traced yet.
4. $P_{\rm hi}(k\ge2)$ is within a factor 1.7 of $P$ at $p\le3\times10^{-5}$. For SI1000 at $10^{-4}$ and
   $2\times10^{-4}$ it is 10 and 5 times $P$, because the strata above $k=6$ and $k=8$ (weight $1.1\times10^{-5}$ and
   $2.1\times10^{-5}$) count as failing with $1-F=1$. More strata there would tighten it.
5. The limit over all strata stays near $10^{-4}$ at every $p$. Zero mode and the census make the pass exact for
   $k\le1$, but those strata carry growth noise at $p$. One pass fault plus one growth fault is second order in $p$,
   the same as $k=2$, and nothing here bounds it. So $P_{\rm hi}(k\ge2)$ is a limit only if growth faults never
   complete a failure with at most one pass fault. Ways to close it: stratify the growth faults as well, or run a
   targeted census of (pass fault, growth fault) pairs.
6. The pilot underestimated SD6 at $10^{-5}$ ($1.6\times10^{-8}$ from two $k=2$ failures, against $3.2\times10^{-8}$
   now). Its boards are kept in `hist/strat_pilot_20261117` and are not in the campaign boards, since the pilot's run
   folders stayed in the lab archive.
