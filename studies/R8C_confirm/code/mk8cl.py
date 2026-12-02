"""R8C laptop sandbox builder: knobs from a protocol.json plus overrides, built at any p with build8l.
    python3 mk8cl.py <src protocol.json> <noise> <p> <out name> '<json overrides>'
writes $HOME/mnt/qcat/studies/R8C_confirm/pir/<name>_<noise>_<p>.* and rewrites sandbox paths to @QCAT_ROOT@."""
import sys, json, os, glob
H = os.path.expanduser('~/mnt/qcat')
ROOT = H + '/src/protosim'
sys.path.insert(0, ROOT)
sys.path.insert(0, H + '/studies/R8C_confirm/code')
from build8l import build_protocol
src, noise, p, name = sys.argv[1:5]
ov = json.loads(sys.argv[5]) if len(sys.argv) > 5 else {}
k = json.load(open(src))['knobs']
k.update(ov)
out = '%s/studies/R8C_confirm/pir/%s_%s_%s.pir' % (H, name, noise, p)
cwd = os.getcwd()
os.chdir(ROOT)
c, meta = build_protocol(3, k, noise, float(p), path=out)
os.chdir(cwd)
w = meta['written']
for f in glob.glob(out[:-4] + '.*.json') + [out]:
    s = open(f).read()
    s2 = s.replace(H + '/src/protosim', '@QCAT_ROOT@/src/protosim').replace(H, '@QCAT_ROOT@')
    if s2 != s:
        open(f, 'w').write(s2)
print(name, noise, p, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
