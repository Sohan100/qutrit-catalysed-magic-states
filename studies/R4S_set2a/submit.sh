#!/bin/bash
# top up R4S's laptop jobs to at most MAX queued + running (agent R4S); specs from pending.txt (noise p seed shots)
MAX=${MAX:-12}
J=$HOME/mnt/qcat/jobs; P=$HOME/mnt/qcat/studies/R4S_set2a/pending.txt; D='{DATA}/R4S_set2a'
n=$(( $(ls $J/queue | grep -c '_R4S_') + $(ls $J/running | grep -c '_R4S_') ))
T=$(date +%s); i=0
while [ $n -lt $MAX ] && [ -s $P ]; do
  set -- $(head -1 $P); nm=$((T+i))_R4S_c_$1_$2_s$3
  printf '{"id": "%s", "cwd": "{PROTOSIM}", "steps": [["python", "%s/code/r4run.py", "%s", "%s", "%s", "%s", "%s/ho", "%s/tables", "{CODE}/win/protosim.exe"]]}\n' $nm $D $1 $2 $3 $4 $D $D > $J/queue/$nm.json.tmp
  mv $J/queue/$nm.json.tmp $J/queue/$nm.json
  tail -n +2 $P > $P.tmp && cat $P.tmp > $P && rm -f $P.tmp 2>/dev/null; echo "queued $nm"
  n=$((n+1)); i=$((i+1))
done
echo "R4S jobs queued+running: $n, pending specs: $(grep -c . $P)"
