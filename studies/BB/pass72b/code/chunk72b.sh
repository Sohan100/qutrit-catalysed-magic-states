#!/bin/bash
# One production chunk of pass72b, start to end: engine and joint GARI-NMS-8 (prod72.sh), first stage and forced gaps
# (stage72.sh), rule b's unforced Tesseract check and its gaps (stage1b.sh, skipped where the first stage is off), and
# the diagnostic gap of every GARI failure (failgap72.sh).
#   chunk72b.sh <noise> <p> <shots> <seed>
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
./prod72.sh $1 $2 $3 $4 && ./stage72.sh $1 $2 $4 && ./stage1b.sh $1 $2 $4 && ./failgap72.sh $1 $2 $4
