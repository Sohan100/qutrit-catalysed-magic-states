"""R12R: zero-rate twin of a PIR (noise lines kept with rate 0, so location indices stay) plus its side files.
    python3 zpir.py <in.pir> <out.pir>"""
import sys, glob, shutil
src, dst = sys.argv[1], sys.argv[2]
N = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
out = []
for L in open(src):
    t = L.split()
    if t and t[0] in N:
        t[1] = '0'; out.append(' '.join(t) + '\n')
    else:
        out.append(L)
open(dst, 'w').write(''.join(out))
sd, dd = src[:-4], dst[:-4]
for f in glob.glob(sd + '.*.json'):
    shutil.copy(f, dd + f[len(sd):])
