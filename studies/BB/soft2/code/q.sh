#!/bin/bash
# q.sh <command...>: run a short command with the venv, pausing our running decoder-queue python (if any) meanwhile
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate && cd $S
P=$(pgrep -f "^python .*code/run_dec.py" | head -1)
if [ -n "$P" ]; then bash code/paused.sh $P "$@"; else "$@"; fi
