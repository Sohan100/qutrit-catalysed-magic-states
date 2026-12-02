#!/bin/bash
# R12R: SI1000 5e-4 scoreboard of the RC-2 held-out chunks (h5R2): hist with est caps, SF0 rows (capped at SF_CAP_DB),
# cultivation comparison (score8c), matched yield against R11Y's current design (cmp_cur.py)
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; C8=@QCAT_ROOT@/data/R8C_confirm
cd @QCAT_ROOT@/root/home/claude/work/protosim
stems=$(for g in $R/out/h5R2_hoF/uf/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f $R/out/h5R2f/$s.r2iG.npz ] && [ -f $R/out/h5R2/$s.rcest.npz ] && echo $R/out/h5R2f/$s; done)
HIST_SRCDIR=$R/out/h5R2 STACK_GROWTH_D=11 python3 $R/code/rchist.py $R/data/hist_R2_5.json $stems | tail -1
SF_CAP_DB=${SF_CAP_DB:-0} python3 $R/code/mkhistF_cap.py $R/data/histSF0_R2_5.json $R/data/hist_R2_5.json SF0 $R/out/h5R2_hoF
for h in hist_R2_5 histSF0_R2_5; do echo "== SI1000 5e-4 RC-2 $h"; python3 $C8/code/score8c.py --ours $R/data/$h.json --c3 $C8/data/cult/c3_SI1000_d3_p0.0005.json --c5 $C8/data/cult/c3_SI1000_d5_p0.0005.json --finj3 0.077 --finj5 0.077 --grid 0.6585,0.6651,0.68,0.6871,0.6971,0.70,0.71 --json $R/data/score_$h.json 2>&1 | sed -n 1,4p; done
python3 $R/code/cmp_cur.py $R/data/histSF0_R2_5.json $Y/data/histSF0_P5.json 0.6585,0.6651,0.6710,0.68,0.6871,0.6971,0.70
