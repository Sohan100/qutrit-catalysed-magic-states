#!/bin/bash
# One class check on a production PIR at 1e-3 (classes72b.py, brk_coef.py, pairs72.py), output in checks/.
#   run_class.sh <noise> <test> <seed> [env assignments ...]
#   tests: bracket (16 shots, all accepted shots scored), coef (A_4), zl (16 shots, scored), window (2 shots, wrong
#   shots scored), window_masks (MASKS=1), window_maskdrop (MASKS=1 MASKDROP=1), stuck (20000 shots, wrong scored),
#   pairs (20000 random pairs x 2 shots, numpy seed = seed, engine seed = seed + 1)
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
noise=$1; test=$2; seed=$3; shift 3
pir=../pir/p72b_${noise}_0.001.pir
q=$(python -c "import qrule72; print(qrule72.q0('$noise', 0.001))")
out=../checks/$test.$noise
mkdir -p ../checks
case $test in
  bracket) env "$@" SCORE=1 JSON_OUT=$out.json nice -n 10 python classes72b.py $pir $q bracket 16 $seed > $out.txt 2>&1;;
  zl) env "$@" SCORE=wrong JSON_OUT=$out.json nice -n 10 python classes72b.py $pir $q zl 16 $seed > $out.txt 2>&1;;
  window) env "$@" SCORE=wrong JSON_OUT=$out.json nice -n 10 python classes72b.py $pir $q window 2 $seed > $out.txt 2>&1;;
  window_masks) env "$@" MASKS=1 SCORE=wrong JSON_OUT=$out.json nice -n 10 python classes72b.py $pir $q window 2 $seed > $out.txt 2>&1;;
  window_maskdrop) env "$@" MASKS=1 MASKDROP=1 SCORE=wrong JSON_OUT=$out.json nice -n 10 python classes72b.py $pir $q window 2 $seed > $out.txt 2>&1;;
  stuck) env "$@" SCORE=wrong JSON_OUT=$out.json nice -n 10 python classes72b.py $pir $q stuck 20000 $seed > $out.txt 2>&1;;
  coef) cd review; mkdir -p ../../tmp/brk_coef_$noise
        env "$@" BRK_TMP=../../tmp/brk_coef_$noise BRK_SEED0=$seed nice -n 10 python brk_coef.py @QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12 ../$pir 0.001 > ../$out.txt 2>&1
        rm -rf ../../tmp/brk_coef_$noise;;
  pairs) env "$@" WINDOW=0 nice -n 10 python pairs72.py $pir $q $out.json 20000 $seed 2 > $out.txt 2>&1
         rm -rf ../checks/pairs_tmp_p72b_${noise}_0.001;;
esac
echo "exit $?" >> ~/LBL/handoff/qcat/studies/BB/pass72b/checks/$test.$noise.txt
