# Census job writer (agent R9D_deep): engine single dump -> catfilter9 -> dec_is (frozen f1) -> g8 --zero (D = 11)
# -> cen9sum.   python3 mkcen9.py <queue dir> <name> <design rx> <noise> <p> <q> [f1 key]
import json, sys, time
qd, name, dx, noise, p, q = sys.argv[1:7]
f1k = sys.argv[7] if len(sys.argv) > 7 else '%s_%s_%s' % (dx, noise, p)
D = '{DATA}/R9D_deep'
W = '%s/cen/%s_%s_%s' % (D, dx, noise, p)
pir = '%s/pir/%s_%s_%s.pir' % (D, dx, noise, p)
tag = '%s/%s.%s.%s.s0' % (W, dx, noise, p)
f1 = '%s/fam/%s.f1.json' % (D, f1k)
py = lambda *a: ['python'] + list(a)
steps = [['tool', 'mkdir', W],
         ['protosim', pir, 'single', 'samples=2', 'dump=1', 'out=' + W + '/raw.jsonl', '>', tag + '.single.json'],
         py(D + '/code/catfilter9.py', pir, W + '/raw.jsonl', tag + '.jsonl', tag + '.cnt.json'),
         ['tool', 'gz', W + '/raw.jsonl'],
         py(D + '/code/dec_is.py', pir, tag + '.jsonl', q, f1, tag + '.o.npz', '>', tag + '.o.log'),
         py(D + '/code/mkeng.py', tag),
         py(D + '/code/g8.py', dx, noise, p, q, D + '/pir', tag, '11', f1, tag + '.g11.npz', '--zero', '>', tag + '.g8.log'),
         py(D + '/code/cen9sum.py', tag, W + '/census.json')]
jid = '%d_R9D_%s' % (int(time.time()), name)
json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open('%s/%s.json' % (qd, jid), 'w'))
print(jid)
