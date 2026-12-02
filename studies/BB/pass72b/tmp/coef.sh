#!/bin/bash
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code/review
source ../../../decoders/venv/bin/activate
mkdir -p ../../tmp/brk_$1
BRK_TMP=../../tmp/brk_$1 BRK_SEED0=220008 nice -n 10 python brk_coef.py @QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12 ../../tmp/cand/$1.pir $2 > ../../logs/dev_coef_$1.log 2>&1
rm -rf ../../tmp/brk_$1
