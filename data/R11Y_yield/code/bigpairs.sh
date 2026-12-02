#!/bin/bash
# R11Y: larger pair tests for SF0 at SI1000 1e-3 (PC design): 600k random pairs and 300k targeted copy-catalyst pairs,
# only flagged-silent and PC rows are decoded (subchkG mode pc)
R=@QCAT_ROOT@/data/R11Y_yield; P=@QCAT_ROOT@/root/home/claude/work/protosim; C=$R/out/chkBig; DP=$R/pir/s10qP2/s10qcrx_SI1000_0.001.pir
mkdir -p $C/pr $C/pt; cd $P
[ -f $C/pr/raw.jsonl ] || engine/protosim $DP strat k=2 shots=600000 seed=7241 abort=0 out=$C/pr/raw.jsonl > $C/pr/raw.engine.json
bash $R/code/subchkG.sh $DP $C/pr/raw.jsonl 600000 $C/pr 7241 s10qcrx SI1000 0.001 1.4e-05 x pc
rm -f $C/pr/raw.jsonl
[ -f $C/pt/raw.jsonl ] || engine/protosim $R/pir/s10qP2T/s10qcrxT_SI1000_0.001.pir strat k=2 shots=300000 seed=7041 abort=0 out=$C/pt/raw.jsonl > $C/pt/raw.engine.json
bash $R/code/subchkG.sh $DP $C/pt/raw.jsonl 300000 $C/pt 7041 s10qcrx SI1000 0.001 1.4e-05 x pc
rm -f $C/pt/raw.jsonl
echo "$(date +%T) bigpairs finished" >> $R/out/cand11.log
