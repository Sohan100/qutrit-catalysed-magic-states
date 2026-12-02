#!/bin/bash
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
pir=$1; tag=$2; seed=$3; shift 3
env "$@" SCORE=wrong JSON_OUT=../tmp/cand/$tag.json nice -n 10 python classes72b.py $pir 9e-5 window 2 $seed > ../logs/dev_$tag.log 2>&1
