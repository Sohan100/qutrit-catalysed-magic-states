#!/bin/bash
# wait for run9 (one core at a time), then run the per-point upper bounds and mining
while ~/bin/labrun status 20261025-015822 | grep -q running; do sleep 30; done
~/bin/labrun -H glaser -n 1 -C ~/LBL/handoff/qcat -- bash @QCAT_ROOT@/studies/LADDER/exact/code/run_points.sh
