# Where the data lives

The repository holds code, circuits and the small summaries every board and figure is computed from: the hist files of
each design (`studies/*/data/`, `studies/ORCH/cc/`), the cultivation curves (`studies/R8C_confirm/data/cult/`,
`studies/ORCH/cc/sweep/cult/c3_*.json`), the sweep's per-point boards (`studies/ORCH/cc/sweep/hist/`) and the seed
ledgers. That is enough to reproduce every board and figure without rerunning a simulation.

Raw engine records and decoder outputs are too large for git. On NERSC they are in the archive next to the run tree,
`/global/cfs/cdirs/m4980/qcat/archive` (`$ARCHIVE` below):

| what | size | where |
|---|---|---|
| held-out pools of the four final designs: zstd tarballs with md5 manifests | 15 GB | `$ARCHIVE/cc_pools` |
| the lab cluster's tree as it was on Dec 2 2026: the hand-off tree with the LADDER, BB and cultivation run outputs, the training chunks of the sweep in $p$ (`archive/sw_train`), the job logs | 40 GB | `$ARCHIVE/lab_cluster` |

Restore a pool folder before rebuilding its board from raw chunks:

```bash
cd $RUN/studies/R12R_rtcorr/out/cc && zstd -dc $ARCHIVE/cc_pools/<folder>.tar.zst | tar -xf -
```

## A known gap

The pools have 11 of their 12 tarballs. `sd6I3.tar.zst`, the run folder of the SD6 $10^{-3}$ pool (engine records
and pass decoding of 150 chunks, seeds 130401 to 130550), was removed from the lab cluster on Oct 21 2026 before it
reached the laptop copy. Its growth and flagged-row tarballs survive, and its board summaries are in the repository,
so the SD6 $10^{-3}$ board still reproduces exactly. To get the raw chunks back, rerun those seeds:
`studies/ORCH/cc/cc_run.py sd6I3 <seed>` for each seed, then rebuild the board and compare it with
`studies/ORCH/cc/hist_sd6I3_PIG0_SF0c53.json`.
