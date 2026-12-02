#!/bin/bash
# Sweep hist of the finished chunks of one (mode, family, p, q), built the way the final boards are: SD6 with prepgate
# (rule PIG0, and for sd6RA the one-check cap at -10 log10 p dB), SI1000 with rchist, then the SF0 rows capped at 53 dB.
# Writes data/ORCH/cc/sweep/hist/<mode>/<family>_<p>_q<q>.json and ..._SF0c53.json. Run with the venv active.
#   swboard.sh <mode train|ho> <family sd6RA|sd6P|siR2|siP> <p> <q>
BASE=$(cd "$(dirname "$0")/../../../.." && pwd)
R=$BASE/data/R12R_rtcorr; SW=$BASE/data/ORCH/cc/sweep
mode=$1; fam=$2; p=$3; q=$4
case $fam in sd6*) noise=SD6; stem=s8frx;; si*) noise=SI1000; stem=s10qrx;; esac
PIR=$SW/pir/${fam}_$p/${stem}_${noise}_$p.pir
W=$R/out/sw/$mode/${fam}_$p/q$q; H=${W}_hoF
O=$SW/hist/$mode; mkdir -p $O; F=$O/${fam}_${p}_q$q
cd $BASE/root/home/claude/work/protosim
ST=$(for g in ${W}f/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f $H/uf/$s.r2iG.npz ] && [ -f $W/$s.rcest.npz ] && grep -q "rchoF done $H $s" $R/out/rcrun.log && echo $s; done)
echo "chunks: $(echo $ST | wc -w)"
[ -z "$ST" ] && exit 1
if [ $noise = SD6 ]; then
  [ $fam = sd6RA ] && export ONECAP_DB=$(python3 -c "import math; print(round(-10 * math.log10($p), 6))")
  STEMS=$(echo $ST | tr ' ' ',') python3 $R/code/prepgate.py PIG0 $F.json $W $PIR | cut -c1-120
  SF_CAP_DB=53 python3 $R/code/mkhistF_cap.py ${F}_SF0c53.json $F.json SF0 $H 1225.1280623608018 | tail -1
else
  HIST_SRCDIR=$W STACK_GROWTH_D=11 python3 $R/code/rchist.py $F.json $(for s in $ST; do echo ${W}f/$s; done) | tail -1
  SF_CAP_DB=53 python3 $R/code/mkhistF_cap.py ${F}_SF0c53.json $F.json SF0 $H | tail -1
fi
