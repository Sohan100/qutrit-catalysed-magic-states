#!/bin/bash
# R12R: run a command after a given PID has exited (polls kill -0 every 30 s).  after.sh <pid> <command ...>
pid=$1; shift
while kill -0 $pid 2>/dev/null; do sleep 30; done
"$@"
