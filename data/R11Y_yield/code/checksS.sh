#!/bin/bash
# R11Y SD6 checks of PI + PC + SF0 on s8f (5e-4): census, random pairs, targeted copy-catalyst pairs (rows with a fired
# preparation detector and kept flagged rows only)
R=@QCAT_ROOT@/data/R11Y_yield; P=@QCAT_ROOT@/root/home/claude/work/protosim; C=$R/out/chkS; R7=@QCAT_ROOT@/data/R7D_design/code
mkdir -p $C/cen $C/pr $C/pt; DP=$R/pir/s8fP2I/s8frx_SD6_0.0005.pir
cd $P
if [ ! -f $C/cen/rows.jsonl ]; then
  engine/protosim $DP single samples=2 dump=1 out=$C/cen/raw.jsonl > $C/cen/single.json
  python3 $R7/conv_single.py $C/cen/raw.jsonl $C/cen/rows > $C/cen/conv.log && rm -f $C/cen/raw.jsonl
fi
nt=$(python3 -c "import json; print(json.load(open('$C/cen/rows.engine.json'))['agg']['shots'])")
bash $R/code/subchkG.sh $DP $C/cen/rows.jsonl $nt $C/cen 0 s8frx SD6 0.0005 2.1e-05 none cpi
[ -f $C/pr/raw.jsonl ] || engine/protosim $DP strat k=2 shots=60000 seed=7231 abort=0 out=$C/pr/raw.jsonl > $C/pr/raw.engine.json
bash $R/code/subchkG.sh $DP $C/pr/raw.jsonl 60000 $C/pr 7231 s8frx SD6 0.0005 2.1e-05 none cpi
[ -f $C/pt/raw.jsonl ] || engine/protosim $R/pir/s8fP2IT/s8frxT_SD6_0.0005.pir strat k=2 shots=60000 seed=7031 abort=0 out=$C/pt/raw.jsonl > $C/pt/raw.engine.json
bash $R/code/subchkG.sh $DP $C/pt/raw.jsonl 60000 $C/pt 7031 s8frx SD6 0.0005 2.1e-05 none cpi
echo "$(date +%T) checksS finished" >> $R/out/cand11.log
# SFp checks (flagged rows with silent pass/final catalyst detectors but a fired preparation detector)
C2=$R/out/chkSp; mkdir -p $C2/cen $C2/pr $C2/pt
bash $R/code/subchkG.sh $DP $C/cen/rows.jsonl $nt $C2/cen 0 s8frx SD6 0.0005 2.1e-05 none cpip
bash $R/code/subchkG.sh $DP $C/pr/raw.jsonl 60000 $C2/pr 7231 s8frx SD6 0.0005 2.1e-05 none cpip
bash $R/code/subchkG.sh $DP $C/pt/raw.jsonl 60000 $C2/pt 7031 s8frx SD6 0.0005 2.1e-05 none cpip
bash $R/code/checksPp.sh
echo "$(date +%T) SFp checks finished" >> $R/out/cand11.log
