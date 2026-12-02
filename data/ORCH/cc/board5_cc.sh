#!/bin/bash
# CC: SD6 board of a held-out pool in the rcloop layout. A copy of R12R's board5.sh with its outputs in data/ORCH/cc,
# so R12R's final board files stay as they are. Run with the venv active.
#   board5_cc.sh <key> [old hist for a pooled second view]
#   key sd6RA5 (SD6 5e-4, RC-A design) needs ONECAP_DB=33 in the environment, as its final board did.
# Rules: RULES (default PIG0, the adopted one). SF0 rows capped at SF_CAP_DB (default 53) by sd6score.sh.
BASE=$(cd "$(dirname "$0")/../../.." && pwd)
R=$BASE/data/R12R_rtcorr; CC=$BASE/data/ORCH/cc; C8=$BASE/data/R8C_confirm
key=$1; OLD=${2:+$(realpath "$2")}; W=$R/out/cc/$key; H=$R/out/cc/${key}_hoF
read -r PIR p <<< "$(cd $CC && python3 -c "import sys; from cc_run import DESIGNS as D; d = D[sys.argv[1]]; print(d[0], d[3])" $key)"
cd $BASE/root/home/claude/work/protosim
ST=$(for g in ${W}f/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f $H/uf/$s.r2iG.npz ] && [ -f $W/$s.rcest.npz ] && grep -q "rchoF done $H $s" $R/out/rcrun.log && echo $s; done | tr '\n' ',' | sed 's/,$//')
echo "chunks: $(echo $ST | tr ',' '\n' | grep -c .)"
if [ "$p" = 0.0005 ]; then G=0.6424,0.6539,0.6561,0.6596,0.6752,0.69,0.70,0.7126; else G=0.25,0.2915,0.30,0.35,0.3699,0.395,0.3991,0.42; fi
for r in ${RULES:-PIG0}; do
  STEMS=$ST python3 $R/code/prepgate.py $r $CC/hist_${key}_$r.json $W $PIR | cut -c1-120
  bash $R/code/sd6score.sh $CC/hist_${key}_$r.json $H $p $G > $CC/board_${key}_$r.txt 2>&1
  if [ -n "$OLD" ]; then
    F=$CC/hist_${key}_${r}_SF0c${SF_CAP_DB:-53}.json
    if [ "$p" = 0.0005 ]; then CCULT="--c3 $C8/data/cult/c3_uniform_d3_p0.0005.json --c5 $C8/data/cult/c3_uniform_d5_p0.0005.json --finj3 0.0934 --finj5 0.0936"; else CCULT=""; fi
    echo "== pooled with $OLD" >> $CC/board_${key}_$r.txt
    python3 $C8/code/score8c.py --ours $F,$OLD $CCULT --grid $G --json ${F%.json}_pooled.score.json >> $CC/board_${key}_$r.txt 2>&1
  fi
done
