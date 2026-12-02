#!/bin/bash
# R12R2: SD6 board of finished held-out chunks of an RC run dir (rcloop layout), rules PIG0 (adopted), PIG, PCL, with and
# without SF0 (cap 53), against cultivation d1 = 3 (5e-4) and the current s8f.   board5.sh <run dir> <hoF dir> <pir> <p> <tag>
R=@QCAT_ROOT@/data/R12R_rtcorr; W=$1; H=$2; PIR=$3; p=$4; tg=$5
cd @QCAT_ROOT@/root/home/claude/work/protosim
ST=$(for g in ${W}f/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f $H/uf/$s.r2iG.npz ] && [ -f $W/$s.rcest.npz ] && grep -q "rchoF done $H $s" $R/out/rcrun.log && echo $s; done | tr '\n' ',' | sed 's/,$//')
echo "chunks: $(echo $ST | tr ',' '\n' | wc -l)"
for r in ${RULES:-PIG0 PIG PCL}; do
  STEMS=$ST python3 $R/code/prepgate.py $r $R/data/sd6/hist_${tg}_$r.json $W $PIR | cut -c1-120
  if [ $p = 0.0005 ]; then G=0.6424,0.6539,0.6561,0.6596,0.6752,0.69,0.70,0.7126; else G=0.25,0.2915,0.30,0.35,0.3699,0.395,0.3991,0.42; fi
  bash $R/code/sd6score.sh $R/data/sd6/hist_${tg}_$r.json $H $p $G > $R/data/sd6/board_${tg}_$r.txt 2>&1
done
