#!/bin/bash
# CC: SI1000 5e-4 board of a held-out pool in the rcloop layout. A copy of R12R's assemble5.sh with new folder and
# output names (data/ORCH/cc), so R12R's final board files stay as they are, and with the chunk check of board5.sh.
# SF0 rows capped at SF_CAP_DB (default 53), as in the final board. Run with the venv active.
#   assemble5_cc.sh [key] [old hist for a pooled second view]      (key default siR25)
BASE=$(cd "$(dirname "$0")/../../.." && pwd)
R=$BASE/data/R12R_rtcorr; CC=$BASE/data/ORCH/cc; C8=$BASE/data/R8C_confirm
key=${1:-siR25}; OLD=${2:+$(realpath "$2")}; W=$R/out/cc/$key; H=$R/out/cc/${key}_hoF
cd $BASE/root/home/claude/work/protosim
stems=$(for g in $H/uf/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f ${W}f/$s.r2iG.npz ] && [ -f $W/$s.rcest.npz ] && grep -q "rchoF done $H $s" $R/out/rcrun.log && echo ${W}f/$s; done)
echo "chunks: $(echo $stems | wc -w)"
HIST_SRCDIR=$W STACK_GROWTH_D=11 python3 $R/code/rchist.py $CC/hist_$key.json $stems | tail -1
F=$CC/histSF0c${SF_CAP_DB:-53}_$key.json
SF_CAP_DB=${SF_CAP_DB:-53} python3 $R/code/mkhistF_cap.py $F $CC/hist_$key.json SF0 $H | tail -1
CCULT="--c3 $C8/data/cult/c3_SI1000_d3_p0.0005.json --c5 $C8/data/cult/c3_SI1000_d5_p0.0005.json --finj3 0.077 --finj5 0.077"
G=0.6373,0.6585,0.6710,0.68,0.6871,0.6971,0.70,0.71
echo "== SI1000 5e-4 $key, SF0 capped at ${SF_CAP_DB:-53} dB"
python3 $C8/code/score8c.py --ours $F $CCULT --grid $G --json ${F%.json}.score.json 2>&1
if [ -n "$OLD" ]; then
  echo "== pooled with $OLD"
  python3 $C8/code/score8c.py --ours $F,$OLD $CCULT --grid $G --json ${F%.json}_pooled.score.json 2>&1
fi
