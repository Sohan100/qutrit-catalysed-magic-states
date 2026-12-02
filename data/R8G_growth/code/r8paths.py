# Path table for agent R8G_growth's scripts: the same code runs on the cloud, in the laptop sandbox and on the Windows
# worker.  Import first, before any protosim or growth module.
import os, sys
if os.path.isdir('@QCAT_ROOT@/data'):
    WHERE = 'win'; Q = '@QCAT_ROOT@'
elif os.path.isdir('@QCAT_ROOT@/root/home/claude/work/protosim'):
    WHERE = 'cloud'; Q = None
else:
    WHERE = 'sandbox'; Q = os.path.expanduser('~/mnt/qcat')
if WHERE == 'cloud':
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
    SCRATCH = '@QCAT_ROOT@/root/tmp/claude-0/scratch'
    DATA = '@QCAT_ROOT@/data'
    ENGINE = PROTO + '/engine/protosim_v9'
    MINE = DATA + '/R8G_growth'
else:
    PROTO = Q + '/root/home/claude/work/protosim'
    SCRATCH = Q + '/root/tmp/claude-0/scratch'
    DATA = Q + '/data'
    ENGINE = Q + '/win/protosim.exe'
    MINE = DATA + '/R8G_growth'
G3SRC = SCRATCH + '/c25/growth3/src'
R2MA = DATA + '/R2M_deep/code/A'
R7F = DATA + '/R7F_lowP/code'
R7H = DATA + '/R7H_transients/code'
CODE = MINE + '/code'
WORK = MINE + '/work'
os.environ.setdefault('G3SRC', G3SRC)
for _p in (PROTO, G3SRC):
    if _p not in sys.path:
        sys.path.insert(0, _p)
