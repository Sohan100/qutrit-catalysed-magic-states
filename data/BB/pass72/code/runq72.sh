#!/bin/bash
# Minimal queue runner: executes the lines of a queue file in order, skipping lines already claimed.  Several
# runners may share one queue (claims are atomic mkdir locks in <queue>.locks/).
#   runq72.sh <queue file>
Q=$1; L=$Q.locks; mkdir -p $L
i=0
while IFS= read -r line; do
  i=$((i+1))
  [ -z "$line" ] && continue
  case "$line" in \#*) continue;; esac
  mkdir $L/$i 2>/dev/null || continue
  echo "$(date +%F_%T) start $i: $line"
  bash -c "$line"; echo "$(date +%F_%T) end $i rc=$?"
done < $Q
