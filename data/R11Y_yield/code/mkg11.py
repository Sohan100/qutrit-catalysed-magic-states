"""R11Y builder wrapper (R10A2's mkg.py, writing into R11Y_yield/pir): python3 mkg11.py <knobs.json> <name> '<json overrides>' [global|module] [p] [builder]"""
import sys, json, os
R = '@QCAT_ROOT@/data/R11Y_yield'
ROOT = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.dont_write_bytecode = True
sys.path.insert(0, ROOT)
sys.path.insert(0, '@QCAT_ROOT@/data/R10A_si1000g/code')
sys.path.insert(1, '@QCAT_ROOT@/data/R8S_sd6/code')
kf, name = sys.argv[1], sys.argv[2]
ov = json.loads(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] else {}
res = sys.argv[4] if len(sys.argv) > 4 else 'global'
p = sys.argv[5] if len(sys.argv) > 5 else '0.001'
bname = sys.argv[6] if len(sys.argv) > 6 else 'build10'
mod = __import__(bname)
k = json.load(open(kf)); k = k.get('knobs', k); k.update(ov)
os.makedirs(R + '/pir/build', exist_ok=True)
out = '%s/pir/build/%s_SI1000_%s.pir' % (R, name, p)
os.chdir(ROOT)
c, meta = mod.build_protocol(3, k, 'SI1000', float(p), path=out, resonator=res)
w = meta['written']
print(name, bname, res, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
