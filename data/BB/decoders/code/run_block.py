"""Work-queue worker: decode shot blocks with one decoder and save per-shot results.

  python run_block.py worker TASKFILE [--hours H]
      TASKFILE lines: "<stem> <decoder> <block>" (comments with #).  The worker scans the file from the top each
      time, claims the first task with no output and no claim (atomic mkdir of a .claim directory), decodes it,
      writes out/<stem>/<decoder>/b<block>.npz, and repeats.  Several workers on several nodes share one file.
      A file named TASKFILE.stop makes every worker exit after its current task.
  python run_block.py one STEM DEC BLOCK      decode one block in the foreground (testing)

Per-shot outputs: pred (packed k observable predictions), fail_block, fail0 (observable 0 wrong), weight (sum of
DEM log-likelihood ratios of the predicted error, NaN for decoders that return observables only), conv, iters,
cpu (thread CPU seconds spent in the decoder call).  Shots with an all-zero memory-basis syndrome are not passed
to the split decoders (they predict no error and cost 0); GARI, which also reads the other basis' detectors, is
called on every shot that has any detection event.
"""
import sys
sys.dont_write_bytecode = True
import json
import os
import socket
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import points  # noqa: E402
import decoders2  # noqa: E402

D = points.D


def out_path(stem, dec, block):
    return os.path.join(D, 'out', stem, dec, 'b%04d.npz' % block)


def decode_block(stem, decname, block, cache):
    key = (stem, decname)
    if key not in cache:
        cache.clear()
        import importlib
        importlib.reload(decoders2)          # pick up decoders added while the worker runs
        dem = points.DEM(stem)
        t0 = time.time()
        dec = decoders2.make(decname, dem, stem)
        cache[key] = (dem, dec, time.time() - t0)
    dem, dec, tsetup = cache[key]
    dets, syn, obs = points.load_block(stem, block, dem)
    shots = syn.shape[0]
    k = dem.k
    pred = np.zeros((shots, k), dtype=np.uint8)
    weight = np.zeros(shots, dtype=np.float64)
    conv = np.ones(shots, dtype=bool)
    iters = np.zeros(shots, dtype=np.int32)
    cpu = np.zeros(shots, dtype=np.float32)
    extra = {}
    full = decname.startswith('gari') or getattr(dec, 'full', False)
    active = dets.any(axis=1) if full else syn.any(axis=1)
    errs = []
    t_wall = time.time()
    for s in np.flatnonzero(active):
        c0 = time.thread_time()
        o = dec.decode(syn[s], dets[s])
        cpu[s] = time.thread_time() - c0
        if 'err' in o:
            e = o['err']
            pred[s] = (dem.L.astype(np.int64) @ e.astype(np.int64)) % 2
            weight[s] = float(e.astype(np.float64) @ dem.llr)
        else:
            pred[s] = o['obs']
            weight[s] = o.get('cost', np.nan)
        conv[s] = o['conv']
        iters[s] = o['iters']
        for kk, v in o.items():
            if kk in ('err', 'obs', 'conv', 'iters', 'cost'):
                continue
            extra.setdefault(kk, np.full(shots, np.nan))[s] = v
    t_wall = time.time() - t_wall
    wrong = pred != obs
    res = dict(pred=np.packbits(pred, axis=1, bitorder='little'), k=k,
               fail_block=wrong.any(axis=1), fail0=wrong[:, 0], weight=weight, conv=conv, iters=iters, cpu=cpu,
               active=active, wall=t_wall, setup=tsetup, host=socket.gethostname(),
               settings=json.dumps(getattr(dec, 'settings', {})))
    for kk, v in extra.items():
        res['x_' + kk] = v
    p = out_path(stem, decname, block)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    tmp = p + '.tmp%d.npz' % os.getpid()
    np.savez_compressed(tmp, **res)
    os.replace(tmp, p)
    return int(wrong.any(axis=1).sum()), int(wrong[:, 0].sum()), float(cpu.sum()), t_wall


def read_tasks(path):
    out = []
    for line in open(path):
        line = line.split('#')[0].strip()
        if not line:
            continue
        a = line.split()
        out.append((a[0], a[1], int(a[2])))
    return out


def worker(taskfile, hours):
    cache = {}
    t_end = time.time() + 3600 * hours
    host = socket.gethostname()
    while time.time() < t_end and not os.path.exists(taskfile + '.stop'):
        got = None
        for stem, dec, b in read_tasks(taskfile):
            p = out_path(stem, dec, b)
            if os.path.exists(p):
                continue
            claim = p[:-4] + '.claim'
            if os.path.exists(claim):
                continue
            if not os.path.exists(points.shot_path(stem, b)):
                continue
            try:
                os.makedirs(os.path.dirname(claim), exist_ok=True)
                os.mkdir(claim)
            except FileExistsError:
                continue
            with open(os.path.join(claim, 'who'), 'w') as f:
                f.write('%s %d %s\n' % (host, os.getpid(), time.strftime('%F %T')))
            got = (stem, dec, b)
            break
        if got is None:
            time.sleep(60)
            continue
        stem, dec, b = got
        try:
            nf, nf0, cpu, wall = decode_block(stem, dec, b, cache)
            print('%s %s %s b%d fail=%d fail0=%d cpu=%.1fs wall=%.1fs' % (time.strftime('%F %T'), stem, dec, b,
                                                                         nf, nf0, cpu, wall), flush=True)
        except Exception as ex:  # keep the worker alive, record the failure
            import traceback
            traceback.print_exc()
            with open(os.path.join(D, 'logs', 'task_errors.txt'), 'a') as f:
                f.write('%s %s %s %d %s: %r\n' % (time.strftime('%F %T'), host, stem, b, dec, ex))
            time.sleep(5)


if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    if sys.argv[1] == 'worker':
        hours = 1000.0
        if '--hours' in sys.argv:
            hours = float(sys.argv[sys.argv.index('--hours') + 1])
        worker(sys.argv[2], hours)
    elif sys.argv[1] == 'one':
        print(decode_block(sys.argv[2], sys.argv[3], int(sys.argv[4]), {}))
