"""Build a candidate PIR from the knobs of an adopted design plus overrides (uses the production builder, unchanged).
    python3 mk.py <base design> <noise> <p> <out stem name> '<json overrides>'"""
import sys, json, os
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
sys.path.insert(0, '@QCAT_ROOT@/data/R7D_design/code')
from build7 import build_protocol
base, noise, p, name, ov = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], json.loads(sys.argv[5] if len(sys.argv) > 5 else '{}')
P = '@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir/%s_%s_%s.protocol.json' % (base, noise, p)
k = json.load(open(P))['knobs']
k.update(ov)
out = '@QCAT_ROOT@/data/R7D_design/pir/%s_%s_%s.pir' % (name, noise, p)
c, meta = build_protocol(3, k, noise, float(p), path=out)
w = meta['written']
print(name, noise, p, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'], 'qudit_ticks', w['qudit_ticks'])
