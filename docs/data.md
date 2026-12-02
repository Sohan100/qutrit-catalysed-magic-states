# Where the data lives

The repository holds code, circuits and the small summaries every board and figure is computed from: the hist files of
each design (`studies/*/data/`, `studies/ORCH/cc/`), the cultivation curves (`studies/R8C_confirm/data/cult/`,
`studies/ORCH/cc/sweep/cult/c3_*.json`), the sweep's per-point boards (`studies/ORCH/cc/sweep/hist/`) and the seed
ledgers. That is enough to reproduce every board and figure without rerunning a simulation.

Raw engine records and decoder outputs are too large for git. They live next to a run tree:

| what | size | where |
|---|---|---|
| held-out pools of the four final designs: 600 chunks as zstd tarballs with md5 manifests | 15 GB | `@QCAT_ARCHIVE@/cc_pools` |
| training chunks of the sweep in $p$, one tarball per point | 11 GB | `@QCAT_ARCHIVE@/sw_train` |
| LADDER and BB run outputs | 11 GB | `studies/LADDER`, `studies/BB` of the run tree |
| cultivation chunks of the sweep | 0.7 GB | `studies/ORCH/cc/sweep/cult` of the run tree |

Restore a pool folder before rebuilding its board from raw chunks:

```bash
cd $RUN/studies/R12R_rtcorr/out/cc && zstd -dc $ARCHIVE/cc_pools/<folder>.tar.zst | tar -xf -
```
