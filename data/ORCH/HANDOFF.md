# Handoff: catalysed magic states against cultivation (state of Oct 18 2026)

This folder holds Sohan's catalyst protocol research as it stood when the Cowork session handed it over. It is self-contained for a Linux machine (the physics cluster or WSL). Read `data/ORCH/GOAL.md` next, above all the section "NEW COMPARISON RULES" and every section dated Oct 17 and Oct 18. The final boards are also in `data/ORCH/catalyst-vs-cultivation-2026-10-18.md`.

## Goal

Our qutrit-catalysed magic state protocol must beat magic state cultivation (Gidney, Shutty, Jones) on all three at once:

1. higher magic state fidelity,
2. comparable or better yield,
3. fewer qubits plus qutrits than the qubits cultivation uses.

Exact T everywhere, never Clifford proxies. Every comparison follows these rules:

1. SI1000 uses GSJ's global resonator rule. Every idle qudit pays $2p$ in any tick that holds a measurement or reset anywhere.
2. Yield is per attempt, and every abort counts on both sides. The restart-folded yield, with cultivation's injection aborts folded the same way, is only a second view.
3. Cuts are tie-safe, at bin edges.
4. A failure is $1-F>10^{-6}$ from the exact engine record. Limits are 90% Poisson, from `dmc_lib`.
5. Volume per output is in R7V's units.
6. Decision rows come from held-out seeds only. A candidate must pass its checks before its held-out run. The checks are zero mode, the single-fault census of every adopted arm, the random pair test, the targeted copy-catalyst pair test and, for anything that keeps flagged rows, the stuck-copy search (R12R NOTES M2 and M10).

## Where things are (BASE is this qcat folder)

- `root@QCAT_ROOT@/root/home/claude/work/protosim`: the simulator. It has the builder (`core/`), gadgets and lookup tables (`gadgets/`), the engine source (`engine/protosim.cpp`), decoders (`post/`) and production circuits (`runs/pir`). The spec is `protosim_spec.md`.
- `root@QCAT_ROOT@/root/tmp/claude-0/scratch`: shared scripts. `t60t.py` is the pass acceptance, `c25/dmc/dmc_lib.py` the Poisson limits and `c25/growth3/src` the growth circuits.
- `data/<agent>/`: one folder per research agent, each with `NOTES.md` (dated milestones) and `REPORT.md`. The four that hold the final designs are as follows:
  - `R10A_si1000g`: the SI1000 pass s10q, the flip1-X growth decoder (`code/stack10/zsplit10.py`, env `STACK_FLIP1=x`) and `code/score10.py`.
  - `R11Y_yield`: PC and SF0, the SI1000 circuits `pir/s10qP2` and `pir/s10qP2_5`, and the pipeline `code/qrun11P.sh`, `code/hoF.sh` and `code/final1e3.sh`.
  - `R12R_rtcorr`: RC-2, RC-A, PIG0, the SF0 cap and the SD6 designs. It holds the chunk loop `code/rcloop.sh` and the board scripts `code/board5.sh`, `code/sd6score.sh`, `code/assemble5.sh` and `code/mkhistF_cap.py`. It also holds `code/prepgate.py` (preparation rules PIG0, PIG, PCL, PI and the one-check cap `ONECAP_DB`) and a private engine `engine/protosim.cpp`, built as `engine/protosim_r12`, which logs real-time corrections.
  - `R8C_confirm`: the cultivation references `data/cult/c3_*.json`, `code/score8c.py` (the scoreboard against cultivation) and `cultsrc/` (GSJ's cultivation sampler, `GSJ_SRC=cultsrc/gsj/src`).
- The scripts above also use code from older agents: `R7D_design`, `R8S_sd6`, `R2I_compact`, `C_catrule`, `R2L_growth`, `A_growth3`, `R7V_cultvol`, `E_protocol`, `R4V_verify` and `R5C_campaign`.
- Bulk engine records (`out/` folders) are not included. The summaries the boards are computed from (`hist_*.json`) are.
- `setup_handoff.sh` rewrites the absolute paths the scripts were written with (`@QCAT_ROOT@/data`, `@QCAT_ROOT@/root/home/claude/work/protosim`, `@QCAT_ROOT@/root/tmp/claude-0/scratch`, `@QCAT_ROOT@`) to this folder. It also builds the engines, makes a Python venv and reproduces the four final boards. Run every script with the venv active (`source venv/bin/activate`), from `root@QCAT_ROOT@/root/home/claude/work/protosim` unless its header says otherwise.

## Final designs (held-out, per attempt, growth into 11x11, SF0 cap 53 dB everywhere)

| setting | design | circuit (under data/) | tag, q, flip | board file (under data/) | $10^{-5}$ / $3\times10^{-6}$ / $10^{-6}$ | cultivation $d_1=3$ |
|---|---|---|---|---|---|---|
| SI1000 $10^{-3}$ | PC + SF0 | `R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.pir` | s10qcrx, 1.4e-05, x | `R12R_rtcorr/data/histSF0cap53_P_1e3.json` | 0.4300 (k24) / 0.3906 (k6) / 0.3555 (k2) | 0.411 / 0.292 / none |
| SI1000 $5\times10^{-4}$ | PC + RC-2 + SF0 | `R12R_rtcorr/pir/s10qR25/s10qrx_SI1000_0.0005.pir` | s10qrx, 7e-06, x | `R12R_rtcorr/data/histSF0c53_R2_5.json` | 0.6998 (k53) / 0.6939 (k15) / 0.6530 (k4) | 0.6971 / 0.6710 / 0.6373 |
| SD6 $10^{-3}$ | PIG0 + PC + SF0 | `R12R_rtcorr/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir` | s8frx, 9e-05, none | `R12R_rtcorr/data/sd6/hist_ho1e3_PIG0_SF0c53.json` | 0.4356 (k15) / 0.3499 (k3) / 0.2881 (k1) | 0.395 / none / none |
| SD6 $5\times10^{-4}$ | RC-A + one-check cap 33 dB + PIG0 + PC + SF0 | `R12R_rtcorr/pir/s8fP2IRA/s8frx_SD6_0.0005.pir` | s8frx, 2.1e-05, none | `R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json` | 0.7231 (k56) / 0.6853 (k11) / 0.6743 (k4) | 0.7126 / 0.6752 / 0.6424 |

- Score the SI1000 $10^{-3}$ and SD6 $10^{-3}$ boards with `R10A_si1000g/code/score10.py 'grow:ZM+C' <board>`.
- Score the two $5\times10^{-4}$ boards with `R8C_confirm/code/score8c.py --ours <board> --c3 <c3 file> --finj3 <f>`. The c3 files are in `R8C_confirm/data/cult/`. Use `c3_SI1000_d3_p0.0005.json` with `--finj3 0.077` for SI1000 and `c3_uniform_d3_p0.0005.json` with `--finj3 0.0934` for SD6.
- Qudits are 128 in the pass and 241 or 266 end to end, against 453 or 461 qubits for cultivation. Volume per output is 2.0 to 2.6 times lower.
- RC is used only at $5\times10^{-4}$. At $10^{-3}$ its rows fail too often (R12R NOTES M5 and M23).
- New chunks: `bash data/R12R_rtcorr/code/rcloop.sh <pir> <tag> <noise> <p> <q> <run dir> <hoF dir> <flip> <seed> [<seed> ...]` runs 200k attempts per seed. Each seed goes through the engine, the pass, the growth, rcest and the SF rows. It works for all four designs (a circuit without RC gets no RC rows). One chunk took 4 to 20 minutes on one cloud core and up to about 4 GB of memory. For many chunks in parallel, run one rcloop.sh call per seed, for example as one SLURM array task each.
- Boards from finished chunks: `board5.sh <run dir> <hoF dir> <pir> <p> <tag>` for SD6 (rules PIG0, PIG, PCL, with `ONECAP_DB=33` in the environment for the RC-A design). `assemble5.sh` (SI1000 $5\times10^{-4}$) and `assemble3.sh` (SI1000 $10^{-3}$, rcloop layout) are written for the run folders `out/h5R2` and `out/h3R2`, so copy them and change the folder names and the PIR for new runs. Read each script's header first.
- `setup_handoff.sh` was tested on a clean copy: it reproduced all four boards exactly, and one 3,000-attempt SD6 chunk ran through rcrun.sh, rcest.py and rchoF.sh.

## Seeds already used (never reuse them)

42xxx, 79xxx, 88xxx, 90001-90199, 91001-91599, 92021+ and 93021+ (cultivation campaign), 101001-102999 (R10A), 103001-106999 (R11Y), 107001-112999 (R12R, R12R2), 120001-122020 (cluster batch 1), 130001 (the handoff test). Start new work at 130101.

## Open items, in the order we suggest

1. **Statistics.** On our own target rows the 90% limit is about 1.5 times the target, as it is for cultivation. Larger held-out pools of the four final designs (tens of millions of attempts each) would tighten every row. The cluster suits this.
2. **Restart-folded view.** In this view we lose every $10^{-5}$ row and all three rows at $5\times10^{-4}$. We keep $3\times10^{-6}$ and $10^{-6}$ at $10^{-3}$.
3. **$p=2\times10^{-3}$.** Neither side resolves $10^{-5}$ there. A three-fault catalyst class sets our floor, and cultivation has the higher maximum yield.
4. **Write-up.** It waits until the research settles. Figures use two agents in a loop, a builder writing TikZ and a reviewer checking PRX Quantum readiness, overlaps and looks.

## Cluster batch 1 (Oct 17)

Batch 1 (`C:\qcat\data\ORCH\cluster\qcat_cluster.tgz`) has 145 cultivation jobs and 120 s8f jobs. The s8f jobs run the old design and are obsolete. The cultivation jobs are still useful as references.
