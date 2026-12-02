#!/bin/bash
# Regenerate set-2b (s2k) pass chunks with the protosim engine, exactly as root/tmp/claude-0/scratch/c25/runjob.sh
# (direct mode, abort=1).  One chunk per (noise, p).  Seeds are listed in ../seeds.txt.
B=@QCAT_ROOT@
S=$B/data/BB/soft2
P=$B/root/home/claude/work/protosim
cd $P
while read name noise p n seed; do
  [ -z "$name" ] && continue
  case $name in \#*) continue;; esac
  tag=$name.$noise.$p.s$seed
  [ -s $S/out/$tag.engine.json ] && continue
  engine/protosim runs/pir/${name}_${noise}_${p}.pir direct shots=$n seed=$seed abort=1 out=$S/out/$tag.jsonl > $S/out/$tag.engine.json.tmp && mv $S/out/$tag.engine.json.tmp $S/out/$tag.engine.json
  echo "$(date +%T) engine done $tag"
done < $S/seeds.txt
