#!/bin/bash
# R10A2: rewrite laptop (worker) paths in PIR json files to cloud paths:  fixpaths.sh <dir> [cloud|laptop]
d=$1; mode=${2:-cloud}
for f in $d/*.json; do
  if [ "$mode" = cloud ]; then
    sed -i -e 's#@QCAT_ROOT@/src/protosim#@QCAT_ROOT@/src/protosim#g' -e 's#@QCAT_ROOT@/studies/#@QCAT_ROOT@/studies/#g' "$f"
  else
    sed -i -e 's#@QCAT_ROOT@/src/protosim#@QCAT_ROOT@/src/protosim#g' -e 's#@QCAT_ROOT@/studies/#@QCAT_ROOT@/studies/#g' "$f"
  fi
done
grep -l "@QCAT_ROOT@" $d/*.json | wc -l
