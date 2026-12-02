"""Cluster job files for the correction-mode catalyst (R11C_catcorr), one chunk per job.

    python mkjobs11c.py OUTDIR [design] [p] [nchunks] [first_seed] [shots] [lam_q] [id_base]

Defaults: s8c 0.001 40 111001 200000 9e-05 (lam_q = the catalyst-verdict error prior that s8f's chunks used at this
p). Steps per chunk, as the s8f chunks of R8S/CL1 up to the pass decoding: rt_outer (column-flip lookup tables),
engine direct with abort=1, t60c (correction-mode acceptance and pass decoding), vol11c (volume), gz. No growth stage.
Outputs under {DATA}/R11C_catcorr/out/<design>_<p>/."""
import json
import os
import sys

OUT = sys.argv[1]
design = sys.argv[2] if len(sys.argv) > 2 else 's8c'
p = sys.argv[3] if len(sys.argv) > 3 else '0.001'
n = int(sys.argv[4]) if len(sys.argv) > 4 else 40
s0 = int(sys.argv[5]) if len(sys.argv) > 5 else 111001
shots = int(sys.argv[6]) if len(sys.argv) > 6 else 200000
q = sys.argv[7] if len(sys.argv) > 7 else '9e-05'
base = int(sys.argv[8]) if len(sys.argv) > 8 else 1960000000   # job id numbers, one range per design
os.makedirs(OUT, exist_ok=True)
pir = '{DATA}/R11C_catcorr/pir/%s_SD6_%s' % (design, p)
od = '{DATA}/R11C_catcorr/out/%s_%s' % (design, p)
code = '{DATA}/R11C_catcorr/code'
for i in range(n):
    s = s0 + i
    pd = '%s/pir_s%d' % (od, s)
    rx = '%s/%srx_SD6_%s' % (pd, design, p)
    stem = '%s/%srx.SD6.%s.s%d' % (od, design, p, s)
    jid = '%d_R11C_%s_p%s_s%d' % (base + i, design, p.replace('0.', ''), s)
    steps = [
        ['tool', 'mkdir', od],
        ['tool', 'mkdir', pd],
        ['python', '{DATA}/R2I_compact/code/rt_outer.py', pir, rx],
        ['protosim', rx + '.pir', 'direct', 'shots=%d' % shots, 'seed=%d' % s, 'abort=1', 'out=' + stem + '.jsonl',
         '>', stem + '.engine.json'],
        ['python', code + '/t60c.py', rx + '.pir', stem + '.jsonl', str(shots), 'layers', q, 'q' + q, '>',
         stem + '.t60c.log'],
        ['python', code + '/vol11c.py', stem, rx + '.pir', '>', stem + '.vol.log'],
        ['tool', 'gz', stem + '.jsonl'],
    ]
    json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open('%s/%s.json' % (OUT, jid), 'w'), indent=1)
print('wrote', n, 'job files to', OUT)
