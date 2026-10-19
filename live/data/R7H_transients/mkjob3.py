# laptop job: dec_s on the natural chunks of one design (gunzip, decode, gz again).  Agent R7H_transients.
#   python3 mkjob3.py <tag> <design> <p> <chunk stem> [<chunk stem> ...]
import json, sys, time
tag, design, p = sys.argv[1], sys.argv[2], sys.argv[3]
q = {'0.0005': '3.3e-06', '0.001': '6.5e-06'}[p]
key = '%s_SI1000_%s' % (design, p)
D = '{DATA}/R7H_transients'
pir = '%s/pir/%s.pir' % (D, key); f1 = '%s/f1/%s.f1.json' % (D, key)
steps = []
for st in sys.argv[4:]:
    pre = '%s/nat/%s' % (D, st)
    steps += [['tool', 'gunzip', pre + '.jsonl.gz'],
              ['python', D + '/code/dec_s.py', pir, pre + '.jsonl', q, f1, pre + '.s.npz', '>', pre + '.s.log'],
              ['tool', 'gz', pre + '.jsonl']]
jid = '%d_R7H_%s' % (int(time.time()), tag)
json.dump(dict(id=jid, cwd='{PROTOSIM}', steps=steps), open('../../jobs/queue/%s.json' % jid, 'w'), indent=1)
print(jid)
