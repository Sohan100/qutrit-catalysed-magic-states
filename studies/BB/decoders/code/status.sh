#!/bin/bash
# progress: finished blocks per point and decoder, running claims, recent errors
D=@QCAT_ROOT@/studies/BB/decoders
date
for s in $(ls $D/out); do
  line="$s"
  for d in $(ls $D/out/$s); do n=$(ls $D/out/$s/$d/*.npz 2>/dev/null | wc -l); c=$(ls -d $D/out/$s/$d/*.claim 2>/dev/null | wc -l); line="$line $d:$n/$c"; done
  echo "$line"
done
echo "total tasks: $(grep -vc '^#' $D/tasks.txt)  done: $(find $D/out -name 'b*.npz' | wc -l)"
tail -3 $D/logs/task_errors.txt 2>/dev/null
