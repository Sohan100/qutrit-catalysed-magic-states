# qcat

Code for the qutrit-catalysed magic-state factory study, plus the tools that run its jobs on the UC Davis physics lab
nodes.

## Layout

| Path | What it is |
|---|---|
| `live/` | Mirror of the code in `C:\qcat`. Generated: edit in `C:\qcat`, then sync. |
| `tools/sync_live.py` | Refreshes `live/` from `C:\qcat`. |
| `tools/qcat_cluster.py` | The cluster bridge: `push`, `start`, `status`, `pull`. |
| `tools/qcat_files.py` | The rules for what counts as code, shared by both scripts. |
| `tools/remote/` | `labrun`, `qcat-status` and `qcat-node-usage`. The bridge keeps copies in `~/bin` on the cluster. |

`C:\qcat` stays the working copy. The laptop worker runs from it, the research agent mounts it, and about 500 files
contain the literal path `C:/qcat`. It also holds about 80 GB of outputs, which OneDrive should not sync.

`live/` tracks the simulator under `root/home/claude/work`, the drivers in `root/tmp/claude-0/scratch`, every study's
`code*` and `pir` folders, the cultivation sampler (`data/R5C_campaign/cult/cult`), and source and docs anywhere else
under `data/`. Tables, samples, `.npz`/`.npy` files, job queues and venvs stay out. That comes to about 2,500 files and
120 MB.

## Keeping the repo current

```
py -3 tools/sync_live.py --dry-run     # list what changed in C:\qcat
py -3 tools/sync_live.py --commit      # copy it into live/ and commit
```

Files deleted from `C:\qcat` are deleted from `live/` too; git keeps the old versions.

## Running jobs on the cluster

Jobs use the same format as `C:\qcat\jobs\queue`. Put the ones meant for the cluster in `C:\qcat\jobs\to_cluster\`, then:

```
py -3 tools/qcat_cluster.py push       # sync code, upload what changed, queue the jobs
py -3 tools/qcat_cluster.py start      # one worker per usable node, one thread per idle core
py -3 tools/qcat_cluster.py status     # counts, live workers, mean runtime per job type
py -3 tools/qcat_cluster.py pull       # bring outputs, results and logs back into C:\qcat
```

Every command takes `--dry-run`. `push` can also take job files or folders instead of `to_cluster\`.

- **push** mirrors `C:\qcat` into `live/`, then uploads the files whose content changed since the last push to
  `/nfs/home/sohan100/LBL/qcat`. On the way it rewrites `C:/qcat` to that path in text files. It also uploads the
  input files the jobs name: existing files, small folders, and circuit prefixes such as `{DATA}/R8S_sd6/pir/s8f_SD6_0.001`.
  Inputs over 20 MB are listed and skipped. It rebuilds `bin/protosim` on a node with g++ (glaser) when the engine
  source changed. Each queued job moves from `to_cluster\` to `C:\qcat\jobs\on_cluster\`, so the laptop worker never
  runs it too.
- **start** skips nodes that refuse the key, already run a worker, or have no idle core. Options: `--nodes hertz,glaser`,
  `--threads N`, `--idle-exit SECONDS` (default 900, after which an idle worker exits).
- **pull** downloads every file the cluster wrote since the last pull, except the code and inputs the bridge uploaded
  itself. It keeps the laptop copy when that one is newer. For files under 50 MB with `.json`, `.log`, `.txt` or `.md`
  extensions, it rewrites the cluster path back to `C:/qcat`. Finished jobs then move from `on_cluster\` to
  `jobs\done\` or `jobs\failed\`, next to their `.result.json`, as if the laptop worker had run them. Pulling while
  jobs run is safe: a later pull fetches anything that changed again.

The bridge records its state on the cluster in `/nfs/home/sohan100/LBL/qcat/.bridge/`: `manifest.json` (a hash of
every uploaded file), `pushes.log` (time, repo commit, file and job counts), `workers.log` and the `last_pull` marker.

## The cluster

- Everything goes through `physauth`. It is only a gateway: a 2-core VM whose CPU lacks AVX2, so nothing runs there.
- Nodes are lab desktops sharing the NFS home. Jobs run at nice 10 on idle cores only. No scheduler or module system.
- The shared home is `/nfs/home/sohan100` on hertz and `/home/sohan100` on glaser and physauth. Only the `/nfs` path
  exists everywhere, which is why the bridge uses it.
- One-time setup (venv without `python3-venv`, engine built with g++ 13.3, Python 3.12.3) and measured runtimes are in
  `/nfs/home/sohan100/LBL/qcat/CLUSTER_NOTES.md`.
- As of 2026-10-19 only hertz and glaser accept the SSH key. Ten nodes refuse it after a reinstall, which needs physics
  IT, and three are down. `start` picks nodes up as they come back.

## Requirements on this laptop

- Windows OpenSSH (`C:\Windows\System32\OpenSSH\ssh.exe`) with the `phys_lab` key loaded in the Windows ssh-agent, and
  the `physauth` and lab-node entries in `~/.ssh/config`. Git Bash's own `ssh` cannot reach that agent.
- Python 3.9 or newer, standard library only.
