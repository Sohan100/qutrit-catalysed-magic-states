#!/bin/bash
# R10A2 cloud growth re-run on existing pass chunks:  grun.sh <design> <variant> '<STACK_GROWTH_KW json>' <seed> [<seed> ...]
# reads $R/out/<design>_g11/<design>rx.SI1000.0.001.s<seed>.* and writes $R/out/<design>_<variant>/
R=@QCAT_ROOT@/data/R10A_si1000g; S=$R/code/stack10
des=$1; var=$2; kw=$3; shift 3
src=$R/out/${des}_g11; dst=$R/out/${des}_${var}; mkdir -p $dst
cd @QCAT_ROOT@/root/home/claude/work/protosim
for s in "$@"; do
  T=$src/${des}rx.SI1000.0.001.s$s; O=$dst/${des}rx.SI1000.0.001.s$s
  cp -n $T.r2iC.npz $O.r2iC.npz; cp -n $T.engine.json $O.engine.json; cp -n $T.r2iV.json $O.r2iV.json 2>/dev/null
  timeout 5400 python3 $S/envrun.py STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_GROWTH_KW="$kw" $S/stage.py growth "$T::$O" $src/pir/${des}rx_SI1000_0.001.pir 1.4e-05 ${des}rx SI1000 p=0.001
  echo "$(date +%T) done $s" >> $dst/grun.log
done
