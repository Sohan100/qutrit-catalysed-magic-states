#!/bin/bash
# One-time setup of the qcat handoff bundle on a Linux machine (the physics cluster or WSL). Run it from this folder:
#     cd <somewhere>/qcat && bash setup_handoff.sh
# PY: python 3.10 to 3.13 (default python3). SKIP_VENV=1 uses PY and its own packages instead of a venv.
# ENGINE_FLAGS: extra g++ flags (leave empty for binaries that run on every node type).
set -eu
BASE=$(pwd)
PY=${PY:-python3}
echo "== qcat handoff setup in $BASE with $($PY --version 2>&1)"

if [ -f .paths_done ]; then
  echo "== paths already rewritten ($(cat .paths_done)), skipping"
else
  echo "== rewrite absolute paths to $BASE"
  $PY - "$BASE" <<'EOF'
import os, sys
base = sys.argv[1]
MAP = [('@QCAT_ROOT@/data', base + '/data'),
       ('@QCAT_ROOT@/root/home/claude/work/protosim', base + '/root/home/claude/work/protosim'),
       ('@QCAT_ROOT@/root/tmp/claude-0/scratch', base + '/root/tmp/claude-0/scratch'),
       ('C:/qcat', base)]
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
            t = s
            for a, b in MAP:
                t = t.replace(a, b)
            if t != s:
                open(p, 'w', encoding='utf-8', newline='\n').write(t)
                n += 1
print('rewrote', n, 'files')
EOF
  echo "$BASE" > .paths_done
fi

mkdir -p data/R10A_si1000g/out data/R11Y_yield/out data/R12R_rtcorr/out data/R8C_confirm/out
echo "== build the engines"
E=root/home/claude/work/protosim/engine
g++ -O3 -std=c++17 ${ENGINE_FLAGS:-} -o $E/protosim $E/protosim.cpp
cp $E/protosim $E/protosim_v9
mkdir -p bin && cp $E/protosim bin/protosim
R=data/R12R_rtcorr/engine
g++ -O3 -std=c++17 ${ENGINE_FLAGS:-} -o $R/protosim_r12 $R/protosim.cpp
$E/protosim data/R12R_rtcorr/pir/s8fP2IRA/s8frx_SD6_0.0005.pir zero shots=20 | head -c 160; echo
$R/protosim_r12 data/R12R_rtcorr/pir/s10qR25/s10qrx_SI1000_0.0005.pir zero shots=20 | head -c 160; echo

echo "== python environment"
if [ "${SKIP_VENV:-0}" = 1 ]; then
  PYX=$(command -v $PY)
else
  [ -x venv/bin/python ] || $PY -m venv venv
  venv/bin/pip install -q --upgrade pip
  venv/bin/pip install -q "numpy>=1.24" scipy stim==1.16.0 pymatching==2.4.0 highspy numba
  venv/bin/pip install -q --no-deps ldpc==2.4.1 sinter==1.15.0
  PYX=$BASE/venv/bin/python
fi
$PYX -c "import numpy, scipy, stim, pymatching, ldpc, numba, highspy; print('python ok', numpy.__version__, stim.__version__, pymatching.__version__)"

echo "== reproduce the four final boards (compare with data/ORCH/HANDOFF.md)"
D=$BASE/data
cd $BASE/root/home/claude/work/protosim
echo "-- SI1000 1e-3"; $PYX $D/R10A_si1000g/code/score10.py 'grow:ZM+C' $D/R12R_rtcorr/data/histSF0cap53_P_1e3.json | sed -n 2,4p
echo "-- SD6 1e-3";    $PYX $D/R10A_si1000g/code/score10.py 'grow:ZM+C' $D/R12R_rtcorr/data/sd6/hist_ho1e3_PIG0_SF0c53.json | sed -n 2,4p
C=$D/R8C_confirm
echo "-- SI1000 5e-4"; $PYX $C/code/score8c.py --ours $D/R12R_rtcorr/data/histSF0c53_R2_5.json --c3 $C/data/cult/c3_SI1000_d3_p0.0005.json --c5 $C/data/cult/c3_SI1000_d5_p0.0005.json --finj3 0.077 --finj5 0.077 | sed -n 2,4p
echo "-- SD6 5e-4";    $PYX $C/code/score8c.py --ours $D/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json --c3 $C/data/cult/c3_uniform_d3_p0.0005.json --c5 $C/data/cult/c3_uniform_d5_p0.0005.json --finj3 0.0934 --finj5 0.0936 | sed -n 2,4p
echo "== setup done"
