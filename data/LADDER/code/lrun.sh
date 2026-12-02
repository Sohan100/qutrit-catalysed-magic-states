#!/bin/bash
# Ladder chunk runner: the plain pass (no PC, PI, RC, PIG0, SF0, C stage, growth).
#   lrun.sh <pir> <q> <out dir> <seed> <shots>
# 1. engine, abort=1: every PS detector (catalyst preparation, copy flags) aborts the attempt -> <tag>.jsonl
# 2. t60t pass acceptance (tl2s policy, layers window, prior q) -> <tag>.jsonl.q<q>.npz with gX, gZ, F per kept attempt
# Writes only under its out dir and data/LADDER/out/lrun.log.
B=@QCAT_ROOT@
E=$B/data/R12R_rtcorr/engine/protosim_r12; P=$B/root/home/claude/work/protosim
pir=$1; q=$2; W=$3; seed=$4; shots=${5:-200000}
mkdir -p $W; tag=$W/$(basename $pir .pir).s$seed
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
source $B/venv/bin/activate
cd $P
t0=$(date +%s)
[ -f $tag.engine.json ] || { $E $pir direct shots=$shots seed=$seed abort=1 out=$tag.jsonl > $tag.engine.tmp && mv $tag.engine.tmp $tag.engine.json; }
t1=$(date +%s)
[ -f $tag.jsonl.q$q.npz ] || python3 $B/root/tmp/claude-0/scratch/t60t.py $pir $tag.jsonl $shots layers $q q$q > $tag.t60t.log 2>&1
t2=$(date +%s)
[ -f $tag.jsonl.q$q.npz ] && gzip -f $tag.jsonl
echo "$(date '+%F %T') $(hostname -s) lrun $(basename $pir) s$seed shots=$shots engine=$((t1-t0))s decode=$((t2-t1))s $([ -f $tag.jsonl.q$q.npz ] && echo ok || echo FAIL)" >> $B/data/LADDER/out/lrun.log
