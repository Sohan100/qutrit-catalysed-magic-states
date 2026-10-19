# One forced-core chunk end to end (agent R8G_growth; R9L_certify copy: own paths, records kept as .gz): R7H's families (fam_r7h + famp: X, XA, P, H2, H, HX, T) are
# forced in the pass (engine forcemulti, natural background, fault logging), the pass is decoded by the production
# decoder with a frozen transient table (R7F's dec_is.py), exact importance weights come from R7H's isw.py, and every
# catalyst-accepted shot is grown with its own natural growth noise into each requested D x D code (g8.py).  Big files
# (shot records, forced lists) are removed at the end.  Steps already done are skipped, so a killed job can be rerun.
#   python fchunk.py <design rx> <noise> <p> <q> <pirdir> <famkey> <f1.json> <n> <seed> <beta> <outdir> <D,D,..>
import sys, os, json, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r9paths as RP
dx, noise, p, q, pirdir, famkey, f1, n, seed, beta, outdir, Ds = sys.argv[1:13]
n = int(n); seed = int(seed)
fwd = lambda x: os.path.abspath(x).replace('\\', '/')   # forward slashes: the engine resolves PIR-relative files by '/'
outdir = fwd(outdir); f1 = fwd(f1); pirdir = fwd(pirdir)
os.makedirs(outdir, exist_ok=True)
pir = '%s/%s_%s_%s.pir' % (pirdir, dx, noise, p)
fam = '%s/fam/%s.fam.json' % (RP.MINE, famkey)
pre = '%s/%s.%s.%s.s%d' % (outdir, dx, noise, p, seed)
code = RP.CODE
py = sys.executable
t0 = time.time()
log = open(pre + '.fchunk.log', 'a')


def run(argv, out=None, cwd=None):
    t1 = time.time()
    if out:
        with open(out, 'w') as fo:
            subprocess.run(argv, check=True, stdout=fo, stderr=log, cwd=cwd)
    else:
        subprocess.run(argv, check=True, stdout=log, stderr=log, cwd=cwd)
    log.write('step %s %.0fs\n' % (os.path.basename(argv[1] if argv[0] == py else argv[0]), time.time() - t1)); log.flush()


natural = (beta == 'natural')      # natural chunk: no forced core, weights 1, core counts kept for classification
if not os.path.exists(pre + '.w.npz'):
    if not os.path.exists(pre + '.engine.json'):
        if natural:
            json.dump({'beta': 'natural', 'n': n, 'seed': seed, 'fam': fam, 'pir': pir}, open(pre + '.gen.json', 'w'))
            run([RP.ENGINE, pir, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=1', 'logf=1', 'out=' + pre + '.jsonl'],
                out=pre + '.engine.json', cwd=os.path.dirname(pir))
        else:
            run([py, code + '/isgen.py', fam, pir, str(n), str(seed), beta, pre])
            run([RP.ENGINE, pir, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=1', 'logf=1', 'forcemulti=' + pre + '.force',
                 'per=1', 'out=' + pre + '.jsonl'], out=pre + '.engine.json', cwd=os.path.dirname(pir))
    if not os.path.exists(pre + '.dec.npz'):
        run([py, code + '/dec_is.py', pir, pre + '.jsonl', q, f1, pre + '.dec.npz'], cwd=RP.PROTO)
    run([py, code + '/isw.py', fam, pir, 'natural' if natural else pre + '.gen.json', pre + '.jsonl', pre + '.dec.npz', pre + '.w.npz'],
        cwd=RP.PROTO)
for D in Ds.split(','):
    out = '%s.g%s.npz' % (pre, D)
    if not os.path.exists(out):
        run([py, code + '/g8.py', dx, noise, p, q, pirdir, pre, D, f1, out], cwd=RP.PROTO)
import gzip, shutil                 # agent R9L_certify: keep the records, compressed, instead of removing them
for ext in ('.jsonl', '.force', '.cores.jsonl'):
    if os.path.exists(pre + ext):
        with open(pre + ext, 'rb') as fi, gzip.open(pre + ext + '.gz', 'wb', compresslevel=6) as fo:
            shutil.copyfileobj(fi, fo, 1 << 20)
        os.remove(pre + ext)
log.write('chunk done %.0fs\n' % (time.time() - t0)); log.close()
print('done', pre, '%.0fs' % (time.time() - t0))
