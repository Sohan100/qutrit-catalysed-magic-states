#!/bin/bash
# paused.sh <pid> <command...>: run a short command while process <pid> (one of ours) is stopped, so that we never
# use more than two cores; the pid always resumes, also on error or interrupt.
PID=$1; shift
kill -STOP $PID
trap 'kill -CONT '$PID'' EXIT INT TERM HUP
"$@"
