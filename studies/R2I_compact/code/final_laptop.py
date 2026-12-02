"""Final laptop tables of agent R2I (worker job).  Waits until no R2I_rx job is queued or running (at most 10 h), then
builds the config (cfg_laptop2.py), the tables (r2i_table.py), the compact export (r2i_pool.py export) and the pooled
table together with the cloud groups (r2i_pool.py pool, r2i_bunp.py).  All outputs go to @QCAT_ROOT@/studies/R2I_compact/tab:
cfg_final.json, table_final.json/.txt, compact_final.json, pool_final.md (pooled table and paired tests),
bunp_final.txt (unpaired B1 vs B0 tests), final.log.
    python final_laptop.py
"""
import glob
import subprocess
import sys
import time

J = '@QCAT_ROOT@/jobs'
R = '@QCAT_ROOT@/studies/R2I_compact'
C = R + '/code'
T = R + '/tab'
LOG = open(T + '/final.log', 'a')


def log(*a):
    LOG.write(time.strftime('%Y-%m-%d %H:%M:%S ') + ' '.join(str(x) for x in a) + '\n')
    LOG.flush()


def busy():
    return glob.glob(J + '/queue/*_R2I_rx_*.json') + glob.glob(J + '/running/*_R2I_rx_*.json')


def run(args, out=None):
    log('run', ' '.join(args))
    r = subprocess.run([sys.executable] + args, capture_output=True, text=True)
    if out:
        open(out, 'w').write(r.stdout)
    else:
        log(r.stdout[-4000:])
    log('rc', r.returncode, r.stderr[-4000:])


t0 = time.time()
while busy() and time.time() - t0 < 10 * 3600:
    time.sleep(120)
log('waited %.0f s, busy %d' % (time.time() - t0, len(busy())))
run([C + '/cfg_laptop2.py', T + '/cfg_final.json'])
run([C + '/r2i_table.py', T + '/cfg_final.json', T + '/table_final.json'], T + '/table_final.txt')
run([C + '/r2i_pool.py', 'export', T + '/table_final.json', 'laptop'], T + '/compact_final.json')
maps = ['B0a,B0ac,B0c,B0p,B0g:B0', 'B0d:B0D', 'B1,B1p:B1']
files = [T + '/compact_cloud_pass.json', T + '/compact_cloud_g.json', T + '/compact_final.json']
run([C + '/r2i_pool.py', 'pool', T + '/pool_final.md'] + files + ['--map'] + maps, T + '/pool_final.txt')
run([C + '/r2i_bunp.py'] + files + ['--map'] + maps, T + '/bunp_final.txt')
log('done')
