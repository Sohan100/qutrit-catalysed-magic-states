# Writes engine + production-decode job files for the R2M_deep held-out chunks into the laptop queue.
#   python3 mkjobs.py <epoch0> <spec,...>   spec = design:seed  (design in dev18j dev22j dev18jrx dev22jrx)
import json, os, sys
Q = os.path.expandvars('$HOME/mnt/qcat/jobs/queue')
NOISE = {'dev18j': 'SI1000', 'dev22j': 'SD6', 'dev18jrx': 'SI1000', 'dev22jrx': 'SD6'}
QV = {'dev18j': '6.5e-06', 'dev22j': '3e-05', 'dev18jrx': '6.5e-06', 'dev22jrx': '3e-05'}
def pir(d):
    n = NOISE[d]
    if d.endswith('rx'):
        return '{DATA}/R2M_deep/pir/%s_%s_0.001.pir' % (d, n)
    return '{PROTOSIM}/runs/pir/%s_%s_0.001.pir' % (d, n)
e0 = int(sys.argv[1])
for k, spec in enumerate(sys.argv[2].split(',')):
    d, s = spec.split(':')
    n = NOISE[d]; q = QV[d]
    stem = '{DATA}/R2M_deep/ho/%s.%s.0.001.s%s' % (d, n, s)
    name = '%d_R2M_eng_%s_s%s' % (e0 + k, d, s)
    steps = [['tool', 'mkdir', '{DATA}/R2M_deep/ho'],
             ['protosim', pir(d), 'direct', 'shots=200000', 'seed=%s' % s, 'abort=1', 'out=%s.jsonl' % stem, '>', '%s.engine.json' % stem],
             ['python', '{SCRATCH}/t60t.py', pir(d), '%s.jsonl' % stem, '200000', 'layers', q, 'q' + q, '>', '%s.t60t.log' % stem],
             ['python', '{DATA}/R2M_deep/code/C/candidate.py', pir(d), '%s.jsonl' % stem, '200000', q, '%s.cand.npz' % stem, '2e-2', '1e-2', '>', '%s.cand.log' % stem],
             ['tool', 'gz', '%s.jsonl' % stem]]
    json.dump({'id': name, 'cwd': '{PROTOSIM}', 'steps': steps}, open(os.path.join(Q, name + '.json'), 'w'))
    print(name)
