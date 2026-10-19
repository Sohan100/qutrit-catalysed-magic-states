# Job writer of agent R8G_growth: one laptop worker job running fchunk.py on a list of seeds.
#   python3 mkjob8.py <queue dir> <name> <design rx> <noise> <p> <q> <beta|natural> <n> <outsub> <D,D> <seed> [<seed> ...]
import json, sys, time
qd, name, dx, noise, p, q, beta, n, outsub, Ds = sys.argv[1:11]
seeds = sys.argv[11:]
key = '%s_%s_%s' % (dx, noise, p)
steps = []
for s in seeds:
    steps.append(['python', '{DATA}/R8G_growth/code/fchunk.py', dx, noise, p, q, '{DATA}/R8G_growth/pir', key,
                  '{DATA}/R8G_growth/fam/%s.f1.json' % key, n, s, beta, '{DATA}/R8G_growth/f/' + outsub, Ds,
                  '>', '{DATA}/R8G_growth/f/%s_s%s.out' % (outsub, s)])
jid = '%d_R8G_%s' % (int(time.time()), name)
json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open('%s/%s.json' % (qd, jid), 'w'))
print(jid)
