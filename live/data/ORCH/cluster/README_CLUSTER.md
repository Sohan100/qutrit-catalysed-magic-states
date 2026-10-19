# qcat on the physics cluster

This bundle runs the circuit-level simulations of the qutrit-catalysed magic-state factory on a cluster. It holds:

- `root/`: the simulator (protosim builder, engine source, decoders) and shared scripts, in the cloud layout.
- `data/<agent>/code`, `data/*/pir`, `data/R5C_campaign/cult/cult`: the analysis code, the circuits and the exact-T
  cultivation sampler.
- `worker_cluster.py`: the job runner (same as the laptop's worker.py, plus `--idle-exit`).
- `jobs_cluster/queue/*.json`: the jobs of this batch. Each job is a list of steps whose first word is `python`, `protosim`
  or `tool`. The worker replaces `{DATA}`, `{PROTOSIM}`, `{SCRATCH}` with folders of this package.
- `setup_cluster.sh`: one-time setup (path rewrite, engine build, Python venv, queue).
- `run_worker_node.sh`: starts one worker on the current node.

## Batch 1

- 145 cultivation jobs `19000xxxxx_CULT_*`: exact-T magic state cultivation (Gidney, Shutty, Jones) at several p, SI1000
  and uniform noise. Each samples for 3300 s (`--max_seconds`) on one core and writes an `.npz` and a `.log` to
  `data/R5C_campaign/cult/out`.
- 120 design jobs `195xxxxxxx_CL1_s8f_*`: our SD6 compact design s8f, 200k attempts each with growth into an 11x11 code,
  at p = 1e-3 (60 jobs), 5e-4 (40) and 2e-3 (20). Results in `data/CL1_cluster/out/s8f_<p>_g11/`. The small summaries
  `hist_*.json`, `points_*.json` and `*.engine.json` are what we need back. The rest stays on the cluster.

One job uses one core. Rough times on one laptop core: cultivation 55 minutes, s8f 15 to 30 minutes at 1e-3 and 5e-4,
about 75 minutes at 2e-3.

## Commands

```
cd ~/LBL/qcat && bash setup_cluster.sh                 # once
BASE=~/LBL/qcat THREADS=4 IDLE_EXIT=60 bash run_worker_node.sh   # a short test on one node, outside the login node
```

The worker moves a job file from `jobs/queue` to `jobs/running` and then to `jobs/done` or `jobs/failed`, with its log in
`jobs/logs`, and rewrites `jobs/worker_<host>.json` every 30 s. Every node's worker shares the same queue folder.
Create `jobs/STOP` to make all workers finish their running jobs and exit.

## Bringing results back

```
cd ~/LBL/qcat && tar czf results_batch1.tgz jobs/done jobs/failed jobs/logs data/R5C_campaign/cult/out \
   $(find data/CL1_cluster -name 'hist_*.json' -o -name 'points_*.json' -o -name '*.engine.json' -o -name '*.log')
```

Download `results_batch1.tgz` and put it in `C:\qcat\data\ORCH\cluster\` on the laptop.
