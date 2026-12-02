# Legacy tools

How the project ran before it moved to NERSC, kept for the record. Their paths point at those machines, and nothing in
the current pipeline calls them.

| folder | what |
|---|---|
| [`laptop/`](laptop/) | the Windows laptop worker (`worker.py`), its installer (`install.py`) and the README of that tree, which lived at `C:\qcat` |
| [`physics-lab/`](physics-lab/) | the bridge to the UC Davis physics lab nodes (`qcat_cluster.py`, `labrun` and the node scripts in `remote/`), the rules for what counted as code (`qcat_files.py`, `track_code.py`), and `setup_handoff.sh`, which set up the hand-off tree there on Oct 19 2026 |

The current tools are [`../../scripts/install.sh`](../../scripts/install.sh), [`../../scripts/worker.py`](../../scripts/worker.py)
and [`../../slurm/worker.sbatch`](../../slurm/worker.sbatch).
