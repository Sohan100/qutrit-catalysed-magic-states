"""Build a design from s8f's knobs plus overrides (R11C_catcorr).

    python mk11c.py <out name> <noise> <p> '<json overrides>'

Knobs come from data/R8S_sd6/pir/s8f_SD6_0.001.protocol.json, then the overrides. Writes
data/R11C_catcorr/pir/<name>_<noise>_<p>.* with build11c (build8 with the laptop protosim root)."""
import glob
import json
import os
import re
import sys

Q = '@QCAT_ROOT@'
ROOT = Q + '/root/home/claude/work/protosim'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from build11c import build_protocol  # noqa: E402

name, noise, p = sys.argv[1:4]
ov = json.loads(sys.argv[4]) if len(sys.argv) > 4 else {}
k = json.load(open(Q + '/data/R8S_sd6/pir/s8f_SD6_0.001.protocol.json'))['knobs']
k.update(ov)
out = '%s/data/R11C_catcorr/pir/%s_%s_%s.pir' % (Q, name, noise, p)
cwd = os.getcwd()
os.chdir(ROOT)
c, meta = build_protocol(3, k, noise, float(p), path=out)
os.chdir(cwd)
w = meta['written']
# Windows writes CRLF and backslash paths; the cluster bridge only rewrites '@QCAT_ROOT@', so normalize both
for f in glob.glob(out[:-4] + '.*.json') + [out]:
    s = open(f, newline='').read()
    s2 = re.sub(r'C:(?:\\\\|\\|/)qcat[^\s"\']*', lambda m: m.group(0).replace('\\\\', '/').replace('\\', '/'),
                s.replace('\r\n', '\n'))
    if s2 != s:
        open(f, 'w', newline='').write(s2)
print(name, noise, p, 'ticks', w['ntick'], 'nloc', w['nloc'], 'peak', w['peak_qubits'], w['peak_qutrits'])
