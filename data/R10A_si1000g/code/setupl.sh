#!/bin/bash
# R10A laptop setup: build10.py / catalyst10.py from the R8S/protosim sources + patches, sandbox variants with laptop paths
set -e
C=$HOME/mnt/qcat/data/R10A_si1000g/code
cd $C
cp $HOME/mnt/qcat/data/R8S_sd6/code/build8.py build8.py
cp $HOME/mnt/qcat/root/home/claude/work/protosim/gadgets/catalyst.py catalyst.py
patch -o /tmp/r10a_b10.py build8.py < build10.patch; cat /tmp/r10a_b10.py > build10.py
patch -o /tmp/r10a_c10.py catalyst.py < catalyst10.patch; cat /tmp/r10a_c10.py > catalyst10.py
md5sum build10.py catalyst10.py
sed -e "s#^HERE = '@QCAT_ROOT@/root/home/claude/work/protosim/protocols'#HERE = os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim/protocols')#" \
    -e "s#sys.path.insert(0, '@QCAT_ROOT@/data/R10A_si1000g/code')#sys.path.insert(0, os.path.expanduser('~/mnt/qcat/data/R10A_si1000g/code'))#" \
    -e "s#from catalyst10 import Catalyst#from catalyst10l import Catalyst#" build10.py > build10l.py
sed -e "s#^HERE = '@QCAT_ROOT@/root/home/claude/work/protosim/gadgets'#HERE = os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim/gadgets')#" catalyst10.py > catalyst10l.py
grep -n "^HERE\|catalyst10l\|R10A_si1000g/code" build10l.py catalyst10l.py
