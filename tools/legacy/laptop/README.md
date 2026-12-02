# qcat: decoder study for the qutrit-catalysed factory

Unpacked at C:\qcat by start_worker.bat. root/ mirrors the cloud layout (home/claude/work/protosim, the pass
simulator and its decoders, and tmp/claude-0/scratch, the production drivers), with every absolute path rewritten
to @QCAT_ROOT@/root by install.py. win/protosim.exe is the engine built for Windows (static, AVX2).
worker.py runs the job files that appear in jobs/queue on 15 threads and writes logs to jobs/logs.
Create jobs/STOP to stop the worker after its running jobs.

## Where this lives

Since 2026-10-19 the whole tree lives in `Summer 2026 Project\qcat` in OneDrive, and `C:\qcat` is a junction to it.
The laptop worker, the research agent's mount and every `@QCAT_ROOT@` path inside the code still work unchanged. Delete
the junction and they all break, so leave it in place.

OneDrive syncs this folder, outputs included (about 80 GB). To stop it from turning outputs into online-only
placeholders, right-click the folder in File Explorer and pick "Always keep on this device".

## Git

Git tracks only the code: about 2,500 files and 120 MB. That covers the simulator under `root/home/claude/work`, the
drivers in `root/tmp/claude-0/scratch`, every study's `code*` and `pir` folders, the cultivation sampler
(`data/R5C_campaign/cult/cult`), source and docs elsewhere under `data/`, and `tools/`. `.gitignore` hides everything
else at the top level (outputs, venvs, job queues), and `tools/track_code.py` adds code by the rules in
`tools/qcat_files.py`:

```
py -3 tools/track_code.py --dry-run                 # what changed in the code
py -3 tools/track_code.py --commit -m "message"     # stage it and commit
```

A plain `git add` skips new files here because of the ignore rules; `track_code.py` force-adds the code ones. Files
deleted or no longer counted as code leave the index; git keeps their history.

## Running jobs on the cluster

Jobs use the same format as `jobs/queue`. Put the ones meant for the cluster in `jobs/to_cluster/`, then:

```
py -3 tools/qcat_cluster.py push       # upload changed code and job inputs, queue the jobs
py -3 tools/qcat_cluster.py start      # one worker per usable node, one thread per idle core
py -3 tools/qcat_cluster.py status     # counts, live workers, mean runtime per job type
py -3 tools/qcat_cluster.py pull       # bring outputs, results and logs back here
```

Every command takes `--dry-run`. `push` can also take job files or folders instead of `jobs/to_cluster/`.

- **push** uploads the code files whose content changed since the last push to `/nfs/home/sohan100/LBL/qcat`. On the
  way it rewrites `@QCAT_ROOT@` to that path in text files. It also uploads the input files the jobs name: existing
  files, small folders, and circuit prefixes such as `{DATA}/R8S_sd6/pir/s8f_SD6_0.001`. Inputs over 20 MB are listed
  and skipped. It rebuilds `bin/protosim` on a node with g++ (glaser) when the engine source changed, and records the
  git commit in the cluster's push log. Each queued job moves from `jobs/to_cluster/` to `jobs/on_cluster/`, so the
  laptop worker never runs it too.
- **start** skips nodes that refuse the key, already run a worker, or have no idle core. Options: `--nodes hertz,glaser`,
  `--threads N`, `--idle-exit SECONDS` (default 900, after which an idle worker exits).
- **pull** downloads every file the cluster wrote since the last pull, except the code and inputs the bridge uploaded
  itself. It keeps the laptop copy when that one is newer. For files under 50 MB with `.json`, `.log`, `.txt` or `.md`
  extensions, it rewrites the cluster path back to `@QCAT_ROOT@`. Finished jobs then move from `jobs/on_cluster/` to
  `jobs/done/` or `jobs/failed/`, next to their `.result.json`, as if the laptop worker had run them. Pulling while
  jobs run is safe: a later pull fetches anything that changed again.

The bridge records its state on the cluster in `/nfs/home/sohan100/LBL/qcat/.bridge/`: `manifest.json` (a hash of
every uploaded file), `pushes.log` (time, commit, file and job counts), `workers.log` and the `last_pull` marker.

## The cluster

- Everything goes through `physauth`. It is only a gateway: a 2-core VM whose CPU lacks AVX2, so nothing runs there.
- Nodes are lab desktops sharing the NFS home. Jobs run at nice 10 on idle cores only. No scheduler or module system.
- The shared home is `/nfs/home/sohan100` on hertz and `/home/sohan100` on glaser and physauth. Only the `/nfs` path
  exists everywhere, which is why the bridge uses it.
- One-time setup (venv without `python3-venv`, engine built with g++ 13.3, Python 3.12.3) and measured runtimes are in
  `/nfs/home/sohan100/LBL/qcat/CLUSTER_NOTES.md`. `tools/remote/` holds `labrun`, `qcat-status` and
  `qcat-node-usage`; the bridge keeps copies in `~/bin` on the cluster.
- As of 2026-10-19 only hertz and glaser accept the SSH key. Ten nodes refuse it after a reinstall: they no longer read
  `~/.ssh/authorized_keys` from the shared home, and three are down. Physics IT's documented fix is to put the public
  key on each machine. `~/bin/lab-add-keys` on physauth (source in `tools/remote/`) does that with one campus
  passphrase login per node and reports whether each node can see the shared home. Run it in your own terminal:
  `ssh physauth`, then `~/bin/lab-add-keys`. `start` picks nodes up as they come back.

## Requirements on the laptop

- Windows OpenSSH (`C:\Windows\System32\OpenSSH\ssh.exe`) with the `phys_lab` key loaded in the Windows ssh-agent, and
  the `physauth` and lab-node entries in `~/.ssh/config`. Git Bash's own `ssh` cannot reach that agent.
- Python 3.9 or newer, standard library only.
