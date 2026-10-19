# laptop sandbox: rebuild a production design with knob overrides (agent E).  cwd must hold the C: symlink.
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_E_laptop import build_protocol
name, noise, p, newname, outdir = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
over = json.loads(sys.argv[6]) if len(sys.argv) > 6 else {}
src = os.environ['PROTOSIM_ROOT'] + '/runs/pir/%s_%s_%g.protocol.json' % (name, noise, p)
pj = json.load(open(src))
knobs = dict(pj['knobs']); knobs.update(over)
out = '%s/%s_%s_%g.pir' % (outdir, newname, noise, p)
c, m = build_protocol(pj['set'], knobs, noise, p, path=out)
print('written', out)
