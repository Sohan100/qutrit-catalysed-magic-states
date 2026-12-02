"""Build the joint hand-off tables of one (design, noise, p, r, readout) in a single process (agent R5K).
    python mktables.py <pir> <q> <tables_dir> <circ_dir> <r> [--uc]
Runs R5H's code3 (hsim.Handoff, jointdec.JointModel) exactly as run_r5h.py does, without shots, so the tables exist
before the hand-off jobs of the point start.  Writes <tables_dir>/R5K_tables_ok.json (file names and sizes)."""
import json, os, sys, time
HOZ = None
for c in ('@QCAT_ROOT@/studies/R5H_handoff2/code3/hoz', os.path.expanduser('~/mnt/qcat/studies/R5H_handoff2/code3/hoz'),
          '@QCAT_ROOT@/studies/R5H_handoff2/code/hoz'):
    if os.path.isdir(c):
        HOZ = c
        break
a = sys.argv[1:]
pir, q, tdir, circ, r = a[0], float(a[1]), a[2], a[3], a[4]
os.environ['HANDOFF_R'] = r
if '--uc' in a:
    os.environ['HANDOFF_UC'] = '1'
sys.path.insert(0, HOZ)
t0 = time.time()
import hsim, jointdec  # noqa: E402
H = hsim.Handoff(pir, circ, verbose=False)
print('Handoff r %d, UC %s, meta r %s, %.0fs' % (H.r, os.environ.get('HANDOFF_UC', '0'), H.meta['r'], time.time() - t0), flush=True)
J = jointdec.JointModel(pir, H, q, tdir, verbose=True)
fs = sorted(f for f in os.listdir(tdir) if f.endswith('.npy'))
info = dict(pir=pir, q=q, r=int(r), uc=('--uc' in a), hoz=HOZ, n_files=len(fs),
            files={f: os.path.getsize(os.path.join(tdir, f)) for f in fs}, seconds=time.time() - t0,
            notes=getattr(J, 'notes', None), t_init=J.t_init)
json.dump(info, open(os.path.join(tdir, 'R5K_tables_ok.json'), 'w'), indent=0, default=str)
print('tables ok: %d files in %s, %.0fs' % (len(fs), tdir, time.time() - t0), flush=True)
