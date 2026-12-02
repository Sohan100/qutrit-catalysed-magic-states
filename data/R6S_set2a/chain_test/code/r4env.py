# Paths for the R4S_set2a scripts on the cloud and on the laptop (agent R4S, round 4): puts the protosim tree and this
# folder on sys.path.  Import it before any protosim module.
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROTOSIM = None
for _p in (os.environ.get('PROTOSIM'), '@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim',
           os.getcwd()):
    if _p and os.path.isdir(os.path.join(_p, 'post')):
        PROTOSIM = _p.replace('\\', '/')
        break
if PROTOSIM and PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
