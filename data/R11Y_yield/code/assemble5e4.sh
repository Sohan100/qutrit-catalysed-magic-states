#!/bin/bash
# R11Y scoreboards at 5e-4: candidate (base runs + SF0 rows) vs current design (R8C3) vs cultivation (R8C3 summaries)
R=@QCAT_ROOT@/data/R11Y_yield; C8=@QCAT_ROOT@/data/R8C_confirm; P=@QCAT_ROOT@/root/home/claude/work/protosim
cd $P
# SD6: PI + PC base runs in s8fC_g11, SF0 rows in hoF_s8fC
if ls $R/out/s8fC_g11f/*.r2iG.npz >/dev/null 2>&1; then
  HIST_SRCDIR=$R/out/s8fC_g11 STACK_GROWTH_D=11 python3 $R/code/hist10.py $R/data/hist_s8fC.json $R/out/s8fC_g11f/s8frx.SD6.0.0005.s* | tail -1
  python3 $R/code/mkhistF.py $R/data/histSF0_s8fC.json $R/data/hist_s8fC.json SF0 $R/out/hoF_s8fC 1225.1
  for h in hist_s8fC histSF0_s8fC; do echo "== SD6 5e-4 $h"; python3 $C8/code/score8c.py --ours $R/data/$h.json --c3 $C8/data/cult/c3_uniform_d3_p0.0005.json --c5 $C8/data/cult/c3_uniform_d5_p0.0005.json --finj3 0.093 --finj5 0.093 --grid 0.60,0.65,0.66,0.6596,0.70 --json $R/data/score_$h.json; done
fi
# SI1000 5e-4: PC base runs in s10qP5_g11, SF0 rows in hoF_P5
if ls $R/out/s10qP5_g11f/*.r2iG.npz >/dev/null 2>&1; then
  HIST_SRCDIR=$R/out/s10qP5_g11 STACK_GROWTH_D=11 python3 $R/code/hist10.py $R/data/hist_P5.json $R/out/s10qP5_g11f/s10qrx.SI1000.0.0005.s* | tail -1
  python3 $R/code/mkhistF.py $R/data/histSF0_P5.json $R/data/hist_P5.json SF0 $R/out/hoF_P5
  for h in hist_P5 histSF0_P5; do echo "== SI1000 5e-4 $h"; python3 $C8/code/score8c.py --ours $R/data/$h.json --c3 $C8/data/cult/c3_SI1000_d3_p0.0005.json --c5 $C8/data/cult/c3_SI1000_d5_p0.0005.json --finj3 0.077 --finj5 0.077 --grid 0.60,0.65,0.6651,0.68,0.70 --json $R/data/score_$h.json; done
fi
