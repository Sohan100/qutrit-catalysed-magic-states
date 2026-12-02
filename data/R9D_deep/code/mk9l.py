"""Laptop sandbox builder: python3 mk8l.py <base design> <noise> <p> <out name> '<json overrides>'
Builds with build8l (= build8 with the sandbox protosim root), writes $HOME/mnt/qcat/data/R9D_deep/pir/<name>_<noise>_<p>.*
and rewrites the sandbox prefix in the json files to @QCAT_ROOT@ (paths the Windows worker reads)."""
import sys, json, os, glob
H = os.path.expanduser('~/mnt/qcat')
ROOT = H + '/root/home/claude/work/protosim'
sys.path.insert(0, ROOT)
sys.path.insert(0, H + '/data/R9D_deep/code')
from build9l import build_protocol
base, noise, p, name = sys.argv[1:5]
ov = json.loads(sys.argv[5]) if len(sys.argv) > 5 else {}
k = json.load(open('%s/runs/pir/%s_%s_%s.protocol.json' % (ROOT, base, noise, p)))['knobs']
k.update(ov)
out = '%s/data/R9D_deep/pir/%s_%s_%s.pir' % (H, name, noise, p)
cwd = os.getcwd()
os.chdir(ROOT)
c, meta = build_protocol(3, k, noise, float(p), path=out)
os.chdir(cwd)
w = meta['written']
for f in glob.glob(out[:-4] + '.*.json') + [out]:
    s = open(f).read()
    s2 = s.replace(H + '/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim').replace(H, '@QCAT_ROOT@')
    if s2 != s:
        open(f, 'w').write(s2)
print(name, noise, p, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
