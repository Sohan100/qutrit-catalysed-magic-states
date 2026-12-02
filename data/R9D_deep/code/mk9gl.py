"""Agent R9D2_deep, laptop sandbox: rebuild a design from the knobs in its protocol.json with a chosen resonator rule
(build9l = build9 with sandbox paths), then rewrite the sandbox prefix to @QCAT_ROOT@ as mk9l.py does.
    python3 mk9gl.py <protocol.json> <noise> <p> <out name> <module|global>"""
import sys, json, os, glob
H = os.path.expanduser('~/mnt/qcat')
ROOT = H + '/root/home/claude/work/protosim'
sys.path.insert(0, ROOT)
sys.path.insert(0, H + '/data/R9D_deep/code')
from build9l import build_protocol
P, noise, p, name, res = sys.argv[1:6]
k = json.load(open(P))['knobs']
k.pop('rt_outer_x', None)
out = '%s/data/R9D_deep/pir/%s_%s_%s.pir' % (H, name, noise, p)
cwd = os.getcwd()
os.chdir(ROOT)
c, meta = build_protocol(3, k, noise, float(p), path=out, resonator=res)
os.chdir(cwd)
w = meta['written']
for f in glob.glob(out[:-4] + '.*.json') + [out]:
    s = open(f).read()
    s2 = s.replace(H + '/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim').replace(H, '@QCAT_ROOT@')
    if s2 != s:
        open(f, 'w').write(s2)
print(name, noise, p, res, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
