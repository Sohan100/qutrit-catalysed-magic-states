#!/bin/bash
# R12R: SI1000 1e-3 scoreboard of the RC-2 held-out chunks (h3R2), SF0 rows capped at 53 dB, against R11Y's PC + SF0
# (capped the same way) and cultivation d1 = 3 (quoted rows)
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield
cd @QCAT_ROOT@/root/home/claude/work/protosim
stems=$(for g in $R/out/h3R2_hoF/uf/*.r2iG.npz; do s=$(basename $g .r2iG.npz); [ -f $R/out/h3R2f/$s.r2iG.npz ] && [ -f $R/out/h3R2/$s.rcest.npz ] && grep -q "rchoF done $R/out/h3R2_hoF $s" $R/out/rcrun.log && echo $R/out/h3R2f/$s; done)
HIST_SRCDIR=$R/out/h3R2 STACK_GROWTH_D=11 python3 $R/code/rchist.py $R/data/hist_R2_3.json $stems | tail -1
echo "chunks: $(echo $stems | wc -w)"; SF_CAP_DB=53 python3 $R/code/mkhistF_cap.py $R/data/histSF0cap53_R2_3.json $R/data/hist_R2_3.json SF0 $R/out/h3R2_hoF
for h in hist_R2_3 histSF0cap53_R2_3; do echo "== SI1000 1e-3 RC-2 $h"; python3 $Y/code/score10.py 'grow:ZM+C' $R/data/$h.json 2>/dev/null | head -4; python3 $Y/code/score10.py 'pass:C' $R/data/$h.json 2>/dev/null | head -4; done
python3 $R/code/cmp_cur.py $R/data/histSF0cap53_R2_3.json $R/data/histSF0cap53_P_1e3.json 0.292,0.35,0.3906,0.40,0.411,0.42,0.43
