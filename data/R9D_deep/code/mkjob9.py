# Job writer of agent R9D_deep (from R8G's mkjob8.py): one laptop worker job running fchunk.py on a list of seeds.
#   python3 mkjob9.py <queue dir> <name> <design rx> <noise> <p> <q> <beta|natural> <n> <outsub> <D,D> <seed> [<seed> ...]
import json, sys, time
qd, name, dx, noise, p, q, beta, n, outsub, Ds = sys.argv[1:11]
seeds = sys.argv[11:]
key = '%s_%s_%s' % (dx, noise, p)
steps = []
f1arg = None
if beta == 'natural-fit':          # natural chunk, transient table fitted on the chunk itself (W2 chunks)
    beta = 'natural'; f1arg = 'fit'
for s in seeds:
    steps.append(['python', '{DATA}/R9D_deep/code/fchunk.py', dx, noise, p, q, '{DATA}/R9D_deep/pir', key,
                  f1arg or ('{DATA}/R9D_deep/fam/%s.f1.json' % key), n, s, beta, '{DATA}/R9D_deep/f/' + outsub, Ds,
                  '>', '{DATA}/R9D_deep/f/%s_s%s.out' % (outsub, s)])
jid = '%d_R9D_%s' % (int(time.time()), name)
json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open('%s/%s.json' % (qd, jid), 'w'))
print(jid)
