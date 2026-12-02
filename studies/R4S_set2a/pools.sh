#!/bin/bash
# pooled evaluation of every complete R4S chunk group in the sandbox (agent R4S); writes out/<group>.{txt,json}
cd $HOME/mnt/qcat/studies/R4S_set2a
for g in SI1000.0.001 SD6.0.001 SI1000.0.0005 SD6.0.0005; do
  n=$(ls ho/s2qj.$g.s*.eval2.json 2>/dev/null | wc -l)
  [ $n -gt 0 ] || continue
  st=$(ls ho/s2qj.$g.s*.eval2.json | sed 's/\.eval2\.json$//')
  timeout 160 python3 code/s_pool.py out/$g $st > /dev/null 2> out/$g.err && echo "$g: $n chunks pooled"
done
