#!/bin/bash
# R11Y checks of PC (+ soft flags): census, random pairs, targeted copy-catalyst pairs; changed and kept rows only
R=@QCAT_ROOT@/data/R11Y_yield; P=@QCAT_ROOT@/root/home/claude/work/protosim; C=$R/out/chkP; R7=@QCAT_ROOT@/data/R7D_design/code
mkdir -p $C/cen $C/pr $C/pt
DP=$R/pir/s10qP2/s10qcrx_SI1000_0.001.pir
cd $P
# census: single mode on the PC PIR, rows compared with R10A2's census rows
if [ ! -f $C/cen/rows.jsonl ]; then
  engine/protosim $DP single samples=2 dump=1 out=$C/cen/raw.jsonl > $C/cen/single.json
  python3 $R7/conv_single.py $C/cen/raw.jsonl $C/cen/rows > $C/cen/conv.log && rm -f $C/cen/raw.jsonl
fi
bash $R/code/candchk.sh @QCAT_ROOT@/data/R10A_si1000g/out/cen_s10q/s10qrx.SI1000.0.001.s0 $C/cen/rows.jsonl $DP 1.4e-05 SI1000 0.001 SF1 $C/cen
# random pairs: same seed as the soft-flag check (base = its unflagged rows)
B=$R/out/chk/pr/u/s10qcrx.SI1000.0.001.s7211; [ -f $B.base.jsonl ] && ln -sf $B.base.jsonl $C/pr/base.s7211.jsonl && cp $B.base.engine.json $C/pr/base.s7211.engine.json
[ -f $C/pr/raw.jsonl ] || engine/protosim $DP strat k=2 shots=60000 seed=7211 abort=0 out=$C/pr/raw.jsonl > $C/pr/raw.engine.json
bash $R/code/candchk.sh $C/pr/base.s7211 $C/pr/raw.jsonl $DP 1.4e-05 SI1000 0.001 SF1 $C/pr
B=$R/out/chk/pt/u/s10qcrx.SI1000.0.001.s7011; [ -f $B.base.jsonl ] && ln -sf $B.base.jsonl $C/pt/base.s7011.jsonl && cp $B.base.engine.json $C/pt/base.s7011.engine.json
[ -f $C/pt/raw.jsonl ] || engine/protosim $R/pir/s10qP2T/s10qcrxT_SI1000_0.001.pir strat k=2 shots=60000 seed=7011 abort=0 out=$C/pt/raw.jsonl > $C/pt/raw.engine.json
bash $R/code/candchk.sh $C/pt/base.s7011 $C/pt/raw.jsonl $DP 1.4e-05 SI1000 0.001 SF1 $C/pt
echo "$(date +%T) checksP finished" >> $R/out/cand11.log
