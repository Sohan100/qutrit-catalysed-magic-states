#!/bin/bash
# R11Y final 1e-3 assembly: base hist of every finished PC chunk that has its SF rows, candidate hists, scoreboard
R=@QCAT_ROOT@/data/R11Y_yield; cd @QCAT_ROOT@/root/home/claude/work/protosim
stems=$(for g in $R/out/hoF_P/uf/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f $R/out/s10qcP_g11f/$s.r2iG.npz ] && echo $R/out/s10qcP_g11f/$s; done)
HIST_SRCDIR=$R/out/s10qcP_g11 STACK_GROWTH_D=11 python3 $R/code/hist10.py $R/data/hist_P_1e3.json $stems | tail -1
for rl in SF0 SFp; do python3 $R/code/mkhistF.py $R/data/hist${rl}_P_1e3.json $R/data/hist_P_1e3.json $rl $R/out/hoF_P; done
python3 $R/code/assemble1e3.py $R/data/histSF0_P_1e3.json > $R/data/score_1e3.txt 2>&1
cat $R/data/score_1e3.txt
