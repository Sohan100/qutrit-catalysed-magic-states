#!/bin/bash
# R11Y SFp checks (flagged rows with silent pass/final catalyst detectors but a fired preparation detector), PC design
R=@QCAT_ROOT@/studies/R11Y_yield; C=$R/out/chkPp; DP=$R/pir/s10qP2/s10qcrx_SI1000_0.001.pir
mkdir -p $C/cen $C/pr $C/pt
nt=$(python3 -c "import json; print(json.load(open('$R/out/chkP/cen/rows.engine.json'))['agg']['shots'])")
bash $R/code/subchkG.sh $DP $R/out/chkP/cen/rows.jsonl $nt $C/cen 0 s10qcrx SI1000 0.001 1.4e-05 x pcp
bash $R/code/subchkG.sh $DP $R/out/chkP/pr/raw.jsonl 60000 $C/pr 7221 s10qcrx SI1000 0.001 1.4e-05 x pcp
bash $R/code/subchkG.sh $DP $R/out/chkP/pt/raw.jsonl 60000 $C/pt 7021 s10qcrx SI1000 0.001 1.4e-05 x pcp
echo "$(date +%T) checksPp finished" >> $R/out/cand11.log
