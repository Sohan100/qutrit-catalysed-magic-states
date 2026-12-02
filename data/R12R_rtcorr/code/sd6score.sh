#!/bin/bash
# R12R2: SD6 5e-4 (or 1e-3) scoreboard of a base hist, with and without SF0 rows (cap SF_CAP_DB, default 53)
#   sd6score.sh <base hist.json> <hoF dir or -> <p 0.0005|0.001> [grid]
R=@QCAT_ROOT@/data/R12R_rtcorr; C8=@QCAT_ROOT@/data/R8C_confirm
H=$1; HO=$2; p=$3; G=${4:-0.6424,0.6539,0.6596,0.6752,0.69,0.70,0.7126}
cd @QCAT_ROOT@/root/home/claude/work/protosim
if [ "$p" = 0.0005 ]; then CC="--c3 $C8/data/cult/c3_uniform_d3_p0.0005.json --c5 $C8/data/cult/c3_uniform_d5_p0.0005.json --finj3 0.0934 --finj5 0.0936"
else CC=""; fi
echo "== $(basename $H)"; python3 $C8/code/score8c.py --ours $H $CC --grid $G --json ${H%.json}.score.json 2>&1 | sed -n 1,12p
if [ "$HO" != - ]; then
  F=${H%.json}_SF0c${SF_CAP_DB:-53}.json
  SF_CAP_DB=${SF_CAP_DB:-53} python3 $R/code/mkhistF_cap.py $F $H SF0 $HO 1225.1280623608018 | tail -1
  echo "== $(basename $F)"; python3 $C8/code/score8c.py --ours $F $CC --grid $G --json ${F%.json}.score.json 2>&1 | sed -n 1,12p
fi
