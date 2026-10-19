# noiseless twin of a PIR: every noise op keeps its targets (same location numbering) with rate 1e-15
import sys, shutil, os
src, dst = sys.argv[1], sys.argv[2]
NOISE = {'QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2'}
with open(src) as f, open(dst, 'w') as g:
    for line in f:
        p = line.split()
        if p and p[0] in NOISE:
            p[1] = '1e-15'; line = ' '.join(p) + '\n'
        g.write(line)
for ext in ('.catalyst.json', '.meta.json', '.outer.json', '.protocol.json'):
    if os.path.exists(src[:-4] + ext):
        shutil.copy(src[:-4] + ext, dst[:-4] + ext)
