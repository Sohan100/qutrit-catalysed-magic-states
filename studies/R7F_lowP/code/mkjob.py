# write one forced-core IS job (agent R7F_lowP)
#   python3 mkjob.py <name> <pirpath under DATA> <design key> <q> <n> <seed> <beta> [--engine-pir <path>] [--queue]
import json, sys, time, os
a = sys.argv[1:]
name, pir, key, q, n, seed, beta = a[:7]
epir = pir
if '--engine-pir' in a:
    epir = a[a.index('--engine-pir') + 1]
D = '{DATA}/R7F_lowP'
pre = '%s/out/%s' % (D, name)
steps = [
    ['python', D + '/code/isgen.py', '%s/fam/%s.fam.json' % (D, key), '{DATA}/' + pir, n, seed, beta, pre],
    ['protosim', '{DATA}/' + epir, 'direct', 'shots=' + n, 'seed=' + seed, 'abort=1', 'logf=1', 'forcemulti=' + pre + '.force',
     'per=1', 'out=' + pre + '.jsonl', '>', pre + '.engine.json'],
    ['python', D + '/code/dec_is.py', '{DATA}/' + pir, pre + '.jsonl', q, '%s/fam/%s.f1.json' % (D, key), pre + '.dec.npz', '>', pre + '.dec.log'],
    ['python', D + '/code/isw.py', '%s/fam/%s.fam.json' % (D, key), '{DATA}/' + pir, pre + '.gen.json', pre + '.jsonl', pre + '.dec.npz',
     pre + '.w.npz', '>', pre + '.w.log'],
    ['tool', 'gz', pre + '.jsonl'],
    ['tool', 'gz', pre + '.force'],
]
jid = '%d_R7F_%s' % (int(time.time()), name)
job = {'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}
dst = os.path.expanduser('~/mnt/qcat/jobs/queue') if '--queue' in a else os.path.expanduser('~/mnt/qcat/studies/R7F_lowP/jobsrc')
json.dump(job, open('%s/%s.json' % (dst, jid), 'w'), indent=1)
print(jid)
