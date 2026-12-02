#!/bin/bash
# one direct-MC production chunk (c25): engine in direct mode, then the production decoder of the set.  No masked or
# volume post-processing (direct counting does not use them).
#   runjob.sh kind name noise p q shots seed      kind: t60t (set 3b) | t60b (set 3a) | bb (set 2) | set1 (strict)
cd @QCAT_ROOT@/root/home/claude/work/protosim
P=@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/prod; S=@QCAT_ROOT@/root/tmp/claude-0/scratch
kind=$1; name=$2; noise=$3; p=$4; q=$5; n=$6; seed=$7
pir=runs/pir/${name}_${noise}_${p}.pir
[ -f $pir ] || { echo "missing $pir"; exit 1; }
tag=$name.$noise.$p.s$seed
[ -f $P/$tag.done ] && exit 0
if [ ! -s $P/$tag.engine.json ]; then
  if [ $kind == set1 ]; then
    engine/protosim $pir direct shots=$n seed=$seed abort=1 out=/dev/null > $P/$tag.engine.json || exit 1
    echo done > $P/$tag.done; exit 0
  fi
  engine/protosim $pir direct shots=$n seed=$seed abort=1 out=$P/$tag.jsonl > $P/$tag.engine.json || exit 1
fi
[ -f $P/$tag.jsonl ] || { [ -f $P/$tag.jsonl.gz ] && zcat $P/$tag.jsonl.gz > $P/$tag.jsonl; }
case $kind in
  t60t) python3 $S/t60t.py $pir $P/$tag.jsonl $n layers $q q$q 2>&1 | grep -v -i warn > $P/$tag.dec.log
        ok=$P/$tag.jsonl.q$q.npz ;;
  t60b) python3 $S/t60b.py $pir $P/$tag.jsonl $n layers $q q$q 2>&1 | grep -v -i warn > $P/$tag.dec.log
        ok=$P/$tag.jsonl.q$q.npz ;;
  bb)   python3 post/bbpass.py $pir $P/$tag.jsonl $n $q bb6 0.002 0 ok 30 2>&1 | grep -v -i "warn\|slice table" > $P/$tag.dec.log
        ok=$P/$tag.jsonl.bb6.npz ;;
esac
if [ -f $ok ]; then
  gzip -1 -f $P/$tag.jsonl
  echo done > $P/$tag.done
fi
echo "=== $(date +%H:%M:%S) $tag"
