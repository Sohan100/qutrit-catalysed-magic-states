#!/bin/bash
# D = 15 pool of the campaign chunks that have a finished D = 11 regrowth in out/g11_<design>/ (same pass shots)
#   ./g15pool.sh dev17lrx | dev22qrx | d17O5 | d22O5
cd $HOME/mnt/qcat/studies/R7D_design
d=$1
case $d in
  dev17lrx) src=$HOME/mnt/qcat/studies/R5C_campaign/dev17l_SI1000_0.001;;
  dev22qrx) src=$HOME/mnt/qcat/studies/R5C_campaign/dev22q_SD6_0.001;;
  d17O5) src=out/d17O5;;
  d22O5) src=out/d22O5;;
esac
stems=""
for p in out/g11_$d/points_*.json; do
  [ -f "$p" ] || continue
  s=$(basename $p .json | sed 's/^points_//')
  [ -f out/g11_$d/$s.growth.ok ] || continue
  stems="$stems $src/$s"
done
n=$(echo $stems | wc -w)
STACK_GROWTH_D=15 timeout 170 python3 code/stack7/points.py compact out/pool_g15_$d.json $stems > /dev/null 2>&1 && echo "pooled D=15 $d: $n chunks"
