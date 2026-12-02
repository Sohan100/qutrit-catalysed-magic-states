#!/bin/bash
# move staged R9L jobs into the worker queue in name order, keeping at most 5 of ours queued (agent R9L_certify)
S=$HOME/mnt/qcat/studies/R9L_certify/jobs_staging; Q=$HOME/mnt/qcat/jobs/queue
n=$(ls $Q | grep -c "_R9L_")
for f in $(ls $S | grep "_R9L_.*\.json$" | sort); do
  [ $n -ge 5 ] && break
  grep -qx "$f" $S/fed.txt && continue
  cp $S/$f $Q/$f.tmp && mv $Q/$f.tmp $Q/$f && echo $f >> $S/fed.txt && n=$((n+1)) && echo "fed $f"
done
echo "queued R9L: $(ls $Q | grep -c _R9L_); running R9L: $(ls $HOME/mnt/qcat/jobs/running | grep -c _R9L_)"
