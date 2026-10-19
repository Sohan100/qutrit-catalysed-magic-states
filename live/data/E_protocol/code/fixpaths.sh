#!/bin/bash
# rewrite the sandbox mount prefix to the Windows root in generated design files
for f in "$@"; do sed -i "s#$HOME/mnt/qcat#C:/qcat#g" "$f"; done
