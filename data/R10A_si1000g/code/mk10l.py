"""R10A laptop sandbox builder: python3 mk10l.py <base protocol.json> <out name> '<json overrides>' [global|module] [p]
Builds with build10l (build10 with sandbox paths), writes ~/mnt/qcat/data/R10A_si1000g/pir/<name>_SI1000_<p>.* and
rewrites the sandbox prefixes to the paths the Windows worker reads (@QCAT_ROOT@/...), as R8S's mk8l.py does."""
import sys, json, os, glob
H = os.path.expanduser('~/mnt/qcat')
ROOT = H + '/root/home/claude/work/protosim'
sys.dont_write_bytecode = True
sys.path.insert(0, ROOT)
sys.path.insert(0, H + '/data/R10A_si1000g/code')
from build10l import build_protocol
base, name = sys.argv[1], sys.argv[2]
ov = json.loads(sys.argv[3]) if len(sys.argv) > 3 else {}
res = sys.argv[4] if len(sys.argv) > 4 else 'global'
p = sys.argv[5] if len(sys.argv) > 5 else '0.001'
k = json.load(open(base))['knobs']
k.update(ov)
out = '%s/data/R10A_si1000g/pir/%s_SI1000_%s.pir' % (H, name, p)
cwd = os.getcwd()
os.chdir(ROOT)
c, meta = build_protocol(3, k, 'SI1000', float(p), path=out, resonator=res)
os.chdir(cwd)
w = meta['written']
for f in glob.glob(out[:-4] + '.*.json') + [out]:
    s = open(f).read()
    s2 = s.replace(ROOT, '@QCAT_ROOT@/root/home/claude/work/protosim').replace(H, '@QCAT_ROOT@')
    if s2 != s:
        open(f, 'w').write(s2)
print(name, res, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
