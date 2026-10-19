# Job files for the laptop worker (agent R9L_certify), written into jobs_staging/.
#   python3 mkjob9.py <epoch> <name> forced <beta> <n per chunk> <seed,seed,..> [p]
#   python3 mkjob9.py <epoch> <name> natural <n per chunk> <seed,seed,..> [p]
import sys, json, os
ep, name, kind = sys.argv[1:4]
D = '{DATA}/R9L_certify'
p = sys.argv[7] if kind == 'forced' and len(sys.argv) > 7 else (sys.argv[6] if kind != 'forced' and len(sys.argv) > 6 else '0.0005')
q = {'0.0005': '3.3e-06', '0.001': '6.5e-06'}[p]
base = ['python', D + '/code/fchunk.py', 'dev18jdhrx', 'SI1000', p, q, D + '/pir', 'dev18jdhrx_SI1000_' + p,
        D + '/fam/dev18jdhrx_SI1000_%s.f1.json' % p]
steps = []
tag = '' if p == '0.0005' else '3'
if kind == 'forced':
    beta, n, seeds = sys.argv[4], sys.argv[5], sys.argv[6]
    for s in seeds.split(','):
        steps.append(base + [n, s, beta, D + '/f' + tag, '15,11', '>', D + '/out/f_s%s.out' % s])
else:
    n, seeds = sys.argv[4], sys.argv[5]
    for s in seeds.split(','):
        steps.append(base + [n, s, 'natural', D + '/n' + tag, '15,11', '>', D + '/out/n_s%s.out' % s])
jid = '%s_R9L_%s' % (ep, name)
os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'jobs_staging'), exist_ok=True)
json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'jobs_staging', jid + '.json'), 'w'))
print(jid)
