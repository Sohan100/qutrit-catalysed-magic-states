#!/bin/bash
# One-time setup of the qcat package on the cluster. Run it from the folder that holds this script:
#     cd ~/LBL/qcat && bash setup_cluster.sh
# Python: set PY to a python >= 3.9 if python3 is older (for example after `module load python`).
set -eu
BASE=$(pwd)
PY=${PY:-python3}
echo "== qcat setup in $BASE with $($PY --version 2>&1)"

echo "== rewrite the laptop paths (@QCAT_ROOT@) to $BASE"
$PY - "$BASE" <<'EOF'
import os, sys
base = sys.argv[1]
TEXT = ('.py', '.sh', '.json', '.pir', '.md', '.txt', '.stim')
n = 0
for top in ('root', 'data'):
    for dp, dn, fn in os.walk(os.path.join(base, top)):
        for f in fn:
            if not f.endswith(TEXT):
                continue
            p = os.path.join(dp, f)
            try:
                s = open(p, encoding='utf-8').read()
            except Exception:
                continue
            if '@QCAT_ROOT@' in s:
                open(p, 'w', encoding='utf-8', newline='\n').write(s.replace('@QCAT_ROOT@', base))
                n += 1
print('rewrote', n, 'files')
EOF

echo "== build the engine (bin/protosim)"
mkdir -p bin
g++ -O3 -std=c++17 ${ENGINE_FLAGS:-} -o bin/protosim root/home/claude/work/protosim/engine/protosim.cpp
./bin/protosim root/home/claude/work/protosim/runs/pir/dev22q_SD6_0.001.pir zero shots=20 | head -c 160; echo

echo "== python environment (venv)"
if [ ! -x venv/bin/python ]; then $PY -m venv venv; fi
venv/bin/pip install -q --upgrade pip
venv/bin/pip install -q "numpy>=1.24" scipy stim==1.16.0 pymatching==2.4.0 highspy numba
venv/bin/pip install -q --no-deps ldpc==2.4.1 sinter==1.15.0
venv/bin/python -c "import numpy, scipy, stim, pymatching, ldpc, numba, highspy; print('python env ok', numpy.__version__, stim.__version__, pymatching.__version__)"

echo "== job folders"
mkdir -p jobs/queue jobs/running jobs/done jobs/failed jobs/logs
n=0
for f in jobs_cluster/queue/*.json; do
  b=$(basename "$f")
  if [ ! -e "jobs/queue/$b" ] && [ ! -e "jobs/done/$b" ] && [ ! -e "jobs/failed/$b" ] && ! ls jobs/running/*"__$b" >/dev/null 2>&1; then
    cp "$f" jobs/queue/ && n=$((n+1))
  fi
done
echo "queued $n job files ($(ls jobs/queue | wc -l) in jobs/queue)"
echo "== setup done"
