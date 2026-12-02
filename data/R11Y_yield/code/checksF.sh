#!/bin/bash
# R11Y soft-flag checks (SF1-added rows): single-fault census (R10A2's census rows), random pairs, targeted copy-catalyst pairs
R=@QCAT_ROOT@/data/R11Y_yield; P=@QCAT_ROOT@/root/home/claude/work/protosim; C=$R/out/chk
mkdir -p $C/cen $C/pr $C/pt
cd $P
# 1. census: R10A2's single-mode rows of s10q (all rows kept by the single mode)
bash $R/code/flagproc.sh @QCAT_ROOT@/data/R10A_si1000g/out/cen_s10q/s10qrx_SI1000_0.001.pir @QCAT_ROOT@/data/R10A_si1000g/out/cen_s10q/s10qrx.SI1000.0.001.s0.jsonl.gz 171554 $C/cen 0
# 2. random pairs: strat k=2 on the full PIR, abort=0, fresh seed
[ -f $C/pr/raw.jsonl ] || engine/protosim $R/pir/s10qS/s10qcrx_SI1000_0.001.pir strat k=2 shots=60000 seed=7211 abort=0 out=$C/pr/raw.jsonl > $C/pr/raw.engine.json
bash $R/code/flagproc.sh $R/pir/s10qS/s10qcrx_SI1000_0.001.pir $C/pr/raw.jsonl 60000 $C/pr 7211
# 3. targeted copy-catalyst pairs: noise only on copies and catalyst qudits (R10A2's T PIR), decoders from the full PIR
[ -f $C/pt/raw.jsonl ] || engine/protosim $R/pir/s10qT/s10qcrxT_SI1000_0.001.pir strat k=2 shots=60000 seed=7011 abort=0 out=$C/pt/raw.jsonl > $C/pt/raw.engine.json
bash $R/code/flagproc.sh $R/pir/s10qS/s10qcrx_SI1000_0.001.pir $C/pt/raw.jsonl 60000 $C/pt 7011
echo "$(date +%T) checksF finished" >> $R/out/flagproc.log
