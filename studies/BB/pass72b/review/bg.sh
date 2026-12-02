#!/bin/bash
# Reviewer: bg.sh <tag> <command ...> runs the command in review/ with the decoder venv at nice 10, detached from the
# ssh session (setsid nohup, output to logs/<tag>.log), records "host pid tag start" in pids.txt and prints the PID.
R=@QCAT_ROOT@/studies/BB/pass72b/review
cd $R
source ../../decoders/venv/bin/activate
tag=$1; shift
setsid nohup nice -n 10 "$@" > logs/$tag.log 2>&1 < /dev/null &
pid=$!
echo "$(hostname -s) $pid $tag $(date +%F_%T)" >> pids.txt
echo "$(hostname -s) $pid $tag"
