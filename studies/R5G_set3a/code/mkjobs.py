"""R5G: write laptop growth jobs by name.   python3 mkjobs.py <epoch> <name> [<name> ...]   (run in the laptop sandbox)"""
import json, os, sys
E = int(sys.argv[1])
G = '{DATA}/R5G_set3a/code/g3a.py'
S3A = ('{PROTOSIM}/runs/pir/s3a_SI1000_0.001.pir', '6.5e-06', 'SI1000')
RX = ('{DATA}/R2J_steane/pir/s3asrx_SD6_0.001.pir', '3e-05', 'SD6')
fresh = ['{DATA}/R4V_verify/s3a/s3a.SI1000.0.001.s%d' % s for s in range(71101, 71109)]
rx = ['{DATA}/R2J_steane/heldout/s3asrx.SD6.0.001.s53201'] + ['{DATA}/R4V_verify/s3rx/s3asrx.SD6.0.001.s%d' % s for s in (71203, 71204, 71221)]
GW = '{DATA}/R5G_set3a/grow'
def base(t): return t.split('/')[-1]
def gstep(t, spec, only, place='base'):
    pir, q, noise = spec
    suf = {'prod': 'p', 'rec': 'r'}[only]
    out = '%s/%s.g3a%s_%s.npz' % (GW, base(t), '' if place == 'base' else '_' + place, suf)
    return ['python', G, 'chunk', t, pir, q, noise, '--only', only, '--place', place, '--out', out, '--work', '{DATA}/R5G_set3a/gwork', '>', out[:-4] + '.log']
J = {}
for i in range(4):
    J['g_P_s3a_%d' % (i + 1)] = [gstep(fresh[2 * i], S3A, 'prod'), gstep(fresh[2 * i + 1], S3A, 'prod')]
    J['o_P_s3a_%d' % (i + 1)] = [gstep(fresh[2 * i], S3A, 'prod', 'off2d'), gstep(fresh[2 * i + 1], S3A, 'prod', 'off2d')]
for t in fresh:
    J['g_R_s3a_%s' % base(t).split('.')[-1]] = [gstep(t, S3A, 'rec')]
for i in range(2):
    J['g_P_s3asrx_%d' % (i + 1)] = [gstep(rx[2 * i], RX, 'prod'), gstep(rx[2 * i + 1], RX, 'prod')]
    J['o_P_s3asrx_%d' % (i + 1)] = [gstep(rx[2 * i], RX, 'prod', 'off2d'), gstep(rx[2 * i + 1], RX, 'prod', 'off2d')]
for t in rx:
    J['g_R_s3asrx_%s' % base(t).split('.')[-1]] = [gstep(t, RX, 'rec')]
q = os.path.expanduser('~/mnt/qcat/jobs/queue')
for nm in sys.argv[2:]:
    j = {'id': '%d_R5G_%s' % (E, nm), 'cwd': '{PROTOSIM}', 'steps': [['tool', 'mkdir', GW]] + J[nm]}
    json.dump(j, open(os.path.join(q, j['id'] + '.json'), 'w')); print(j['id'])
