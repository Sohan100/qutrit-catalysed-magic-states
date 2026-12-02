#!/bin/bash
# R11Y PC + SF0 checks (census, random pairs, targeted copy-catalyst pairs), then the 104001 SF0 rows
R=@QCAT_ROOT@/data/R11Y_yield; P=@QCAT_ROOT@/root/home/claude/work/protosim; C=$R/out/chkP; R7=@QCAT_ROOT@/data/R7D_design/code
mkdir -p $C/cen $C/pr $C/pt; DP=$R/pir/s10qP2/s10qcrx_SI1000_0.001.pir
cd $P
if [ ! -f $C/cen/rows.jsonl ]; then
  engine/protosim $DP single samples=2 dump=1 out=$C/cen/raw.jsonl > $C/cen/single.json
  python3 $R7/conv_single.py $C/cen/raw.jsonl $C/cen/rows > $C/cen/conv.log && rm -f $C/cen/raw.jsonl
fi
nt=$(python3 -c "import json; print(json.load(open('$C/cen/rows.engine.json'))['agg']['shots'])")
bash $R/code/subchk.sh $DP $C/cen/rows.jsonl $nt $C/cen 0
[ -f $C/pr/raw.jsonl ] || engine/protosim $DP strat k=2 shots=60000 seed=7221 abort=0 out=$C/pr/raw.jsonl > $C/pr/raw.engine.json
bash $R/code/subchk.sh $DP $C/pr/raw.jsonl 60000 $C/pr 7221
[ -f $C/pt/raw.jsonl ] || engine/protosim $R/pir/s10qP2T/s10qcrxT_SI1000_0.001.pir strat k=2 shots=60000 seed=7021 abort=0 out=$C/pt/raw.jsonl > $C/pt/raw.engine.json
bash $R/code/subchk.sh $DP $C/pt/raw.jsonl 60000 $C/pt 7021
# preparation-targeted pairs: noise only on catalyst data and catalyst ancillas (cd, ca, cb) in the preparation
echo "$(date +%T) checksP2 finished" >> $R/out/cand11.log
