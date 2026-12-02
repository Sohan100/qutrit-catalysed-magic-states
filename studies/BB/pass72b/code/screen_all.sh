#!/bin/bash
# pass72b design screening (as pass72's screen_all.sh): every variant is mkpir.py's knobs plus the overrides below,
# 6,000 attempts, one seed per noise point for all variants (seeds.txt: 220001 to 220004, zero mode 220005).
# Output: one JSON line per variant and point (code/varcmp.py) in logs/screen_<tag>.jsonl.
#   screen_all.sh <tag> <workers> < variant list (lines: name|json overrides|noise list)
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
tag=$1; nw=${2:-4}
out=../logs/screen_$tag.jsonl
jobs=../tmp/screen_$tag.jobs
: > $jobs
while IFS='|' read -r name over noises; do
  [ -z "$name" ] && continue
  case "$name" in \#*) continue;; esac
  for np_ in $noises; do
    noise=${np_%@*}; p=${np_#*@}
    case "$noise $p" in
      "SD6 0.0005") s=220001;; "SD6 0.001") s=220002;; "SI1000 0.0005") s=220003;; "SI1000 0.001") s=220004;;
    esac
    printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$noise" "$p" "$s" "$over" >> $jobs
  done
done
export out
run1() { IFS=$'\t' read -r name noise p s over <<< "$1"; VARDEC=1 nice -n 10 python varcmp.py "${name}" $noise $p 6000 $s "$over" 220005 2>&1 | tail -1 >> $out; }
export -f run1
cat $jobs | tr '\n' '\0' | xargs -0 -P $nw -I{} bash -c 'run1 "$@"' _ {}
echo done >> ../logs/screen_$tag.done
