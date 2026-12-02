#!/bin/bash
# R11Y: subset check run.  subchk.sh <decoder pir> <rows jsonl> <n_total> <out dir> <name>
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
DP=$1; src=$2; nt=$3; O=$4; nm=$5; mkdir -p $O/u $O/uf; U=$O/u/s10qcrx.SI1000.0.001.s$nm
cd $P
[ -f $U.added.json ] || python3 $R/code/mksub.py $DP $src $nt $U > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $R/code/t60s.py $DP $U.jsonl $nt $U.added.json $U.t60s.npz 1.4e-05 > $U.t60s.log 2>&1
[ -f $U.r2iC.npz ] || R11Y_SUBSET=$U.added.json python3 $R/code/candidate11.py $DP $U.jsonl $nt 1.4e-05 $U.r2iC.npz 2e-2 1e-2 > $U.r2iC.log 2>&1
[ -f $O/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x $S/stage.py growth "$U::$O/uf/$(basename $U)" $DP 1.4e-05 s10qcrx SI1000 p=0.001
python3 $R/code/chkcount.py $U $O/uf/$(basename $U) > $O/check_$nm.json
echo "$(date +%T) subchk done $O $nm" >> $R/out/cand11.log
