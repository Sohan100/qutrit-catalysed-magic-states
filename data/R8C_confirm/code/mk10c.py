"""R8C3 cloud builder for R10A2's SI1000 design at other p (global resonator rule), reading R10A2's code only.
    python3 mk10c.py <protocol.json> <name> <p> [global|module]
Writes @QCAT_ROOT@/data/R8C_confirm/pir10/<name>_SI1000_<p>.*"""
import sys, json, os
sys.dont_write_bytecode = True
ROOT = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, ROOT)
sys.path.insert(0, '@QCAT_ROOT@/data/R10A_si1000g/code')
sys.path.insert(1, '@QCAT_ROOT@/data/R8S_sd6/code')
import build10
kf, name, p = sys.argv[1], sys.argv[2], sys.argv[3]
res = sys.argv[4] if len(sys.argv) > 4 else 'global'
k = json.load(open(kf)); k = k.get('knobs', k)
out = '@QCAT_ROOT@/data/R8C_confirm/pir10/%s_SI1000_%s.pir' % (name, p)
os.chdir(ROOT)
c, meta = build10.build_protocol(3, k, 'SI1000', float(p), path=out, resonator=res)
w = meta['written']
print(name, p, res, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
