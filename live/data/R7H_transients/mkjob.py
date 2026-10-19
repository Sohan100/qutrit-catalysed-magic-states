# laptop job writer for forced chunks (agent R7H_transients)
import json, sys, time
tag, design, p, n, seed, beta = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
q = {'0.0005': '3.3e-06', '0.001': '6.5e-06'}[p]
key = '%s_SI1000_%s' % (design, p)
D = '{DATA}/R7H_transients'
pir = '%s/pir/%s.pir' % (D, key); fam = '%s/fam/%s.fam.json' % (D, key); f1 = '%s/f1/%s.f1.json' % (D, key)
pre = '%s/lout/%s_s%d' % (D, tag, seed)
steps = [
 ['python', D + '/code/isgen.py', fam, pir, str(n), str(seed), beta, pre],
 ['protosim', pir, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=1', 'logf=1', 'forcemulti=' + pre + '.force', 'per=1', 'out=' + pre + '.jsonl', '>', pre + '.engine.json'],
 ['python', D + '/code/dec_is.py', pir, pre + '.jsonl', q, f1, pre + '.o.dec.npz', '>', pre + '.o.dec.log'],
 ['python', D + '/code/isw.py', fam, pir, pre + '.gen.json', pre + '.jsonl', pre + '.o.dec.npz', pre + '.o.w.npz', '>', pre + '.o.w.log'],
 ['python', D + '/code/dec_h.py', pir, pre + '.jsonl', q, f1, pre + '.h.dec.npz', '>', pre + '.h.dec.log'],
 ['python', D + '/code/isw.py', fam, pir, pre + '.gen.json', pre + '.jsonl', pre + '.h.dec.npz', pre + '.h.w.npz', '>', pre + '.h.w.log'],
 ['tool', 'gz', pre + '.jsonl'], ['tool', 'gz', pre + '.force']]
jid = '%d_R7H_%s_s%d' % (int(time.time()), tag, seed)
json.dump(dict(id=jid, cwd='{PROTOSIM}', steps=steps), open('../../jobs/queue/%s.json' % jid, 'w'), indent=1)
print(jid)
