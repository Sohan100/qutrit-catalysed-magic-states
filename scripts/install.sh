#!/bin/bash
# Make a run tree from this repository. Simulations, boards and job queues run inside the run tree, so the repository
# stays clean. The script copies the tracked files, fills in the path tokens, builds both engines and a Python venv.
#   scripts/install.sh <run dir> [--archive DIR] [--march ARCH] [--no-venv]
# --archive  where packed raw outputs live (fills @QCAT_ARCHIVE@; default <run dir>/archive)
# --march    g++ -march value, e.g. native or znver3 (default: none, so the binaries run on any x86-64 node)
# --no-venv  use PY (default python3) and its own packages instead of a venv
# Where python cannot make a venv with pip (no python3-venv), set GET_PIP to a local get-pip.py.
# Running it again on the same run dir copies the files again and rebuilds; outputs already there stay.
set -eu
REPO=$(cd "$(dirname "$0")/.." && pwd)
[ $# -ge 1 ] || { sed -n 2,9p "$0"; exit 1; }
RUN=$1; shift
ARCHIVE=; MARCH=; VENV=1
while [ $# -gt 0 ]; do
  case $1 in
    --archive) ARCHIVE=$2; shift 2;;
    --march) MARCH="-march=$2"; shift 2;;
    --no-venv) VENV=0; shift;;
    *) echo "unknown option $1"; exit 1;;
  esac
done
mkdir -p "$RUN"; RUN=$(cd "$RUN" && pwd)
ARCHIVE=${ARCHIVE:-$RUN/archive}
PY=${PY:-python3}
[ "$RUN" != "$REPO" ] || { echo "the run dir must not be the repository itself"; exit 1; }

echo "== copy the tracked files of $REPO into $RUN"
LIST=$RUN/.installed_files
git -C "$REPO" ls-files > "$LIST"
(cd "$REPO" && tar cf - -T "$LIST") | (cd "$RUN" && tar xf -)   # -T, not xargs: xargs would split it into several archives
$PY "$REPO/scripts/fill_paths.py" "$RUN" "$ARCHIVE" "$LIST"
mkdir -p "$ARCHIVE" "$RUN/jobs"/{queue,running,done,failed,logs}
git -C "$REPO" rev-parse HEAD > "$RUN/.installed_commit"

echo "== build the engines"
E=$RUN/src/protosim/engine
g++ -O3 -std=c++17 $MARCH -o "$E/protosim" "$E/protosim.cpp"
cp "$E/protosim" "$E/protosim_v9"
mkdir -p "$RUN/bin" && cp "$E/protosim" "$RUN/bin/protosim"
R12=$RUN/studies/R12R_rtcorr/engine
g++ -O3 -std=c++17 $MARCH -o "$R12/protosim_r12" "$R12/protosim.cpp"

echo "== python environment"
if [ $VENV = 1 ]; then
  if [ ! -x "$RUN/venv/bin/python" ] && ! $PY -m venv "$RUN/venv" > /dev/null 2>&1; then
    # no python3-venv (the UC Davis lab nodes): a venv without pip, then pip from a local get-pip.py
    [ -n "${GET_PIP:-}" ] || { echo "$PY cannot make a venv with pip; set GET_PIP to a local get-pip.py"; exit 1; }
    rm -rf "$RUN/venv"; $PY -m venv --without-pip "$RUN/venv"
    "$RUN/venv/bin/python" "$GET_PIP" -q
  fi
  "$RUN/venv/bin/python" -m pip install -q --upgrade pip
  "$RUN/venv/bin/python" -m pip install -q -r "$REPO/requirements.txt"
  "$RUN/venv/bin/python" -m pip install -q --no-deps ldpc==2.4.1 sinter==1.15.0
  PYX=$RUN/venv/bin/python
else
  # a shim, so the scripts that call venv/bin/python3 or source venv/bin/activate use PY. Wrappers, not symlinks:
  # a symlink to another venv's python would start without that venv's packages.
  PYX=$(command -v $PY)
  mkdir -p "$RUN/venv/bin"
  for n in python python3; do printf '#!/bin/sh\nexec "%s" "$@"\n' "$PYX" > "$RUN/venv/bin/$n"; chmod +x "$RUN/venv/bin/$n"; done
  printf 'export VIRTUAL_ENV="%s"\nexport PATH="%s/bin:$PATH"\n' "$RUN/venv" "$RUN/venv" > "$RUN/venv/bin/activate"
fi
$PYX -c "import numpy, scipy, stim, pymatching, ldpc, numba, highspy; print('python ok:', numpy.__version__, stim.__version__, pymatching.__version__)"

echo "== installed commit $(cat "$RUN/.installed_commit") into $RUN"
echo "   check it with: bash $RUN/tests/check_install.sh $RUN [--strat-smoke]"
