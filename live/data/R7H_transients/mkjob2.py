# laptop job writer for forced chunks with a choice of decoders (agent R7H_transients)
#   python3 mkjob2.py <tag> <design> <p> <n> <seed> <beta> <decoders: o,s,h>
import json, sys, time
tag, design, p, n, seed, beta, decs = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], sys.argv[7].split(',')
q = {'0.0005': '3.3e-06', '0.001': '6.5e-06'}[p]
key = '%s_SI1000_%s' % (design, p)
D = '{DATA}/R7H_transients'
pir = '%s/pir/%s.pir' % (D, key); fam = '%s/fam/%s.fam.json' % (D, key); f1 = '%s/f1/%s.f1.json' % (D, key)
pre = '%s/lout/%s_s%d' % (D, tag, seed)
script = {'o': 'dec_is.py', 's': 'dec_s.py', 'h': 'dec_h.py'}
steps = [['python', D + '/code/isgen.py', fam, pir, str(n), str(seed), beta, pre],
         ['protosim', pir, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=1', 'logf=1', 'forcemulti=' + pre + '.force', 'per=1', 'out=' + pre + '.jsonl', '>', pre + '.engine.json']]
for v in decs:
    steps.append(['python', D + '/code/' + script[v], pir, pre + '.jsonl', q, f1, pre + '.%s.dec.npz' % v, '>', pre + '.%s.dec.log' % v])
    steps.append(['python', D + '/code/isw.py', fam, pir, pre + '.gen.json', pre + '.jsonl', pre + '.%s.dec.npz' % v, pre + '.%s.w.npz' % v, '>', pre + '.%s.w.log' % v])
steps += [['tool', 'gz', pre + '.jsonl'], ['tool', 'gz', pre + '.force']]
jid = '%d_R7H_%s_s%d' % (int(time.time()), tag, seed)
json.dump(dict(id=jid, cwd='{PROTOSIM}', steps=steps), open('../../jobs/queue/%s.json' % jid, 'w'), indent=1)
print(jid)
