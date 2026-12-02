# Running a campaign

## Install

```bash
git clone https://github.com/Sohan100/qutrit-catalysed-magic-states.git
cd qutrit-catalysed-magic-states
bash scripts/install.sh $RUN --archive $ARCHIVE
bash $RUN/tests/check_install.sh $RUN --strat-smoke
```

`install.sh` makes a run tree at `$RUN`. It copies the tracked files, writes the run tree's absolute path wherever the
code says `@QCAT_ROOT@` and `$ARCHIVE` wherever it says `@QCAT_ARCHIVE@`, builds both engines with g++ and makes a venv with the
pinned versions in [`../requirements.txt`](../requirements.txt). Every run, board and job queue lives in the run tree,
so the clone stays clean. To pick up a code change, commit it and run `install.sh` again on the same run tree; outputs
already there stay.

`check_install.sh` must end with `ALL CHECKS PASSED`. It rebuilds the four final circuits byte for byte, runs the
engine's zero mode on them, reproduces the four final boards of [`../notes/HANDOFF.md`](../notes/HANDOFF.md) to the
last digit and, with `--strat-smoke`, runs one fault-order chunk through the whole pipeline.

On Perlmutter, load Python 3.12 before installing, because the system `python3` is 3.6:

```bash
module load cray-python/3.12.12
Q=/global/cfs/cdirs/m4980/qcat
PY=python3 bash scripts/install.sh $Q/run --archive $Q/archive
```

The run tree and the archive live on project m4980's community file system, which keeps files and has room for
millions of them. `$PSCRATCH` is faster but purges files left unused for eight weeks, and a run tree with its outputs
needs hundreds of thousands of inodes.

## The pipeline of one chunk

A chunk is 200,000 attempts of one circuit at one $p$, decoded at one decoder prior $q$.
[`../studies/R12R_rtcorr/code/rcloop.sh`](../studies/R12R_rtcorr/code/rcloop.sh) runs it:

1. `rcrun.sh`: the engine, the split of flagged rows, pass acceptance (`src/shared/t60t.py`), the pass stage and growth
   into $11\times11$
2. `rcest.py`: the decoder-confidence estimate of every kept row
3. `rchoF.sh`: the flagged rows under the SF0 rule, with their own pass acceptance and growth

Boards come from the chunk folders: `prepgate.py` with rule PIG0 for SD6 or `rchist.py` for SI1000, then
`mkhistF_cap.py`, which adds the SF0 rows capped at 53 dB, scored by [`../studies/R10A_si1000g/code/score10.py`](../studies/R10A_si1000g/code/score10.py) or
[`../studies/R8C_confirm/code/score8c.py`](../studies/R8C_confirm/code/score8c.py).

## Queueing and running jobs

The circuits of the sweep in $p$ are not stored. Build the ones a campaign needs first, in the run tree, with
`python studies/ORCH/cc/sweep/build_sweep.py <SD6|SI1000> <p>`, which takes seconds per point.

Jobs are small JSON files in `$RUN/jobs/queue`. The scripts that queue them pick fresh seeds from their ledger:

| what | queue it with | runs |
|---|---|---|
| held-out chunks of a final design | `studies/ORCH/cc/cc_mkjobs.py` | `cc_run.py` |
| the sweep in $p$ | `studies/ORCH/cc/sweep/sw_mkjobs.py` | `swrun.py` |
| fault-order chunks | `studies/ORCH/cc/sweep/strat/strat_mkjobs.py` | `stratrun.py` |
| cultivation | `studies/ORCH/cc/sweep/cult_mkjobs.py` | `cultrun.py` |

The worker ([`../scripts/worker.py`](../scripts/worker.py)) takes jobs in name order, one per thread, and moves each to
`done/` or `failed/` next to a `.result.json`. On Perlmutter one worker fills a CPU node:

```bash
sbatch --account=<project> slurm/worker.sbatch $RUN 100
```

Several such jobs can share one queue. Create `$RUN/jobs/STOP` to make every worker finish its running jobs and exit.

## Boards and figures

```bash
bash studies/ORCH/cc/sweep/swboard.sh <mode> <family> <p> <q>     # one sweep or strat point, run in $RUN
python studies/ORCH/cc/sweep/strat/stratscore.py <family> <p>      # combine the fault-order strata of one point
python studies/ORCH/cc/figs/fig_vs_p_oct22.py                     # figures against p
```
