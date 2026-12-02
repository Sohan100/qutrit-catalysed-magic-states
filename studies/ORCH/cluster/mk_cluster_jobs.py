"""Write the job files of the first cluster batch (runs in the laptop sandbox, from @QCAT_ROOT@).

    python3 mk_cluster_jobs.py OUTDIR

s8f (SD6 compact design) chunks of 200k attempts with growth into 11x11, held-out seeds 120001+ (1e-3), 121001+ (5e-4),
122001+ (2e-3). Same steps as R8C's laptop chunk jobs, outputs under {DATA}/CL1_cluster/out/s8f_<p>_g11.
Names start at 1950000000 so they sort after the campaign's cultivation jobs (19000xxxxx_CULT_...).
"""
import json, os, sys

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
PTS = [  # p, pir prefix, q, n chunks, first seed
    ('0.001', '{DATA}/R8S_sd6/pir/s8f_SD6_0.001', '9e-05', 60, 120001),
    ('0.0005', '{DATA}/R8C_confirm/pir/s8f_SD6_0.0005', '2.1e-05', 40, 121001),
    ('0.002', '{DATA}/R8C_confirm/pir/s8f_SD6_0.002', '0.00018', 20, 122001),
]
k = 0
for p, pir, q, n, s0 in PTS:
    od = '{DATA}/CL1_cluster/out/s8f_%s_g11' % p
    for i in range(n):
        s = s0 + i
        pd = '%s/pir_s%d' % (od, s)
        rx = '%s/s8frx_SD6_%s' % (pd, p)
        stem = '%s/s8frx.SD6.%s.s%d' % (od, p, s)
        jid = '%d_CL1_s8f_p%s_s%d' % (1950000000 + k, p.replace('0.', ''), s)
        k += 1
        steps = [
            ['tool', 'mkdir', od],
            ['tool', 'mkdir', pd],
            ['python', '{DATA}/R2I_compact/code/rt_outer.py', pir, rx],
            ['protosim', rx + '.pir', 'direct', 'shots=200000', 'seed=%d' % s, 'abort=1', 'out=' + stem + '.jsonl',
             '>', stem + '.engine.json'],
            ['python', '{SCRATCH}/t60t.py', rx + '.pir', stem + '.jsonl', '200000', 'layers', q, 'q' + q, '>',
             stem + '.t60t.log'],
            ['python', '{DATA}/R7D_design/code/stack7/stage.py', 'pass', stem, rx + '.pir', q, 's8frx', 'SD6'],
            ['python', '{DATA}/R7D_design/code/stack7/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=11',
             '{DATA}/R7D_design/code/stack7/stage.py', 'growth', stem, rx + '.pir', q, 's8frx', 'SD6', 'p=' + p],
            ['python', '{DATA}/R4V_verify/code/wrap.py', stem + '.d.log', '{DATA}/R4V_verify/code/r2i_d.py', stem,
             rx + '.pir', q, '1e-4'],
            ['tool', 'gz', stem + '.jsonl'],
            ['python', '{DATA}/R7D_design/code/stack7/envrun.py', 'STACK_GROWTH_D=11',
             '{DATA}/R7D_design/code/stack7/points.py', 'compact', '%s/points_s8f_s%d.json' % (od, s), stem],
            ['python', '{DATA}/R4V_verify/code/wrap.py', stem + '.hist.log', '{DATA}/R7D_design/code/stack7/envrun.py',
             'STACK_GROWTH_D=11', '{DATA}/R8C_confirm/code/hist8.py', '%s/hist_s8f_%s_s%d.json' % (od, p, s), stem],
        ]
        json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open('%s/%s.json' % (OUT, jid), 'w'), indent=1)
print('wrote', k, 'job files to', OUT)
