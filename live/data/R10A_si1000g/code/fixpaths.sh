#!/bin/bash
# R10A2: rewrite laptop (worker) paths in PIR json files to cloud paths:  fixpaths.sh <dir> [cloud|laptop]
d=$1; mode=${2:-cloud}
for f in $d/*.json; do
  if [ "$mode" = cloud ]; then
    sed -i -e 's#C:/qcat/root/home/claude/work/protosim#/home/claude/work/protosim#g' -e 's#C:/qcat/data/#/tmp/claude-0/decstudy/#g' "$f"
  else
    sed -i -e 's#/home/claude/work/protosim#C:/qcat/root/home/claude/work/protosim#g' -e 's#/tmp/claude-0/decstudy/#C:/qcat/data/#g' "$f"
  fi
done
grep -l "C:/qcat" $d/*.json | wc -l
