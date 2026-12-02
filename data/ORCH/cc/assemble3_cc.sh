#!/bin/bash
# CC: SI1000 1e-3 board of a held-out pool in the rcloop layout. A copy of R12R's assemble3.sh with new folder and
# output names (data/ORCH/cc), so R12R's board files stay as they are, the chunk check of assemble5_cc.sh, and the
# design of HANDOFF.md (PC + SF0, R11Y pir/s10qP2) in place of R12R's RC-2 runs. SF0 rows capped at SF_CAP_DB
# (default 53). Scored with score10.py, as HANDOFF.md says for 1e-3, and with score8c.py without cultivation (it adds
# k, P90, V/out and the restart-folded view). Cultivation at 1e-3 is quoted (d1 = 3: 0.411 / 0.292 / none), so the
# score10 grid holds its yields. Run with the venv active.
#   assemble3_cc.sh [key] [old hist for a pooled second view]      (key default siP3)
BASE=$(cd "$(dirname "$0")/../../.." && pwd)
R=$BASE/data/R12R_rtcorr; CC=$BASE/data/ORCH/cc; C8=$BASE/data/R8C_confirm; S10=$BASE/data/R10A_si1000g/code/score10.py
key=${1:-siP3}; OLD=${2:+$(realpath "$2")}; W=$R/out/cc/$key; H=$R/out/cc/${key}_hoF
cd $BASE/root/home/claude/work/protosim
stems=$(for g in $H/uf/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f ${W}f/$s.r2iG.npz ] && [ -f $W/$s.rcest.npz ] && grep -q "rchoF done $H $s" $R/out/rcrun.log && echo ${W}f/$s; done)
echo "chunks: $(echo $stems | wc -w)"
HIST_SRCDIR=$W STACK_GROWTH_D=11 python3 $R/code/rchist.py $CC/hist_$key.json $stems | tail -1
F=$CC/histSF0c${SF_CAP_DB:-53}_$key.json
SF_CAP_DB=${SF_CAP_DB:-53} python3 $R/code/mkhistF_cap.py $F $CC/hist_$key.json SF0 $H | tail -1
echo "== SI1000 1e-3 $key, SF0 capped at ${SF_CAP_DB:-53} dB"
python3 $S10 'grow:ZM+C' $F
python3 $C8/code/score8c.py --ours $F --json ${F%.json}.score.json 2>&1
if [ -n "$OLD" ]; then
  echo "== pooled with $OLD"
  python3 $S10 'grow:ZM+C' $F $OLD
  python3 $C8/code/score8c.py --ours $F,$OLD --json ${F%.json}_pooled.score.json 2>&1
fi
