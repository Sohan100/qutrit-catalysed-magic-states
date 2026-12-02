# dev13a with the resonator idle applied across modules (sensitivity check): a qubit idles at 2p in any tick with a
# qubit or qutrit measurement or reset, and likewise for qutrits
import sys, json, subprocess
sys.path.insert(0, '.'); sys.path.insert(0, 'validate')
from protocols.build import build_protocol
V = json.load(open('@QCAT_ROOT@/root/tmp/claude-0/scratch/V13A.json'))
noise, p = sys.argv[1], float(sys.argv[2])
path = 'runs/pir/dev13g_%s_%g.pir' % (noise, p)
c, meta = build_protocol(3, V, noise, p, path=path, resonator='global')
print('written', meta['written'])
z = subprocess.run(['engine/protosim', path, 'zero', 'shots=30', 'seed=3'], capture_output=True, text=True)
zj = json.loads(z.stdout); print('zero', zj['violations'], zj['min_F'])
