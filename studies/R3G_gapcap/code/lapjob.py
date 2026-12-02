"""R3G_gapcap laptop driver: pass-part gaps (ppgap2.run) for a list of chunks, skipping finished ones.
    python lapjob.py <spec.json>
spec: {"out_dir": DIR, "work": DIR, "chunks": [{"tag", "pir", "q", "noise", "mode", "ref", "rec": bool, "out"}]}
A chunk whose reference npz does not exist yet is skipped (rerun the job later).  One log line per chunk."""
import contextlib
import io
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ppgap2  # noqa: E402


def main():
    spec = json.load(open(sys.argv[1]))
    os.makedirs(spec['out_dir'], exist_ok=True)
    for c in spec['chunks']:
        out = os.path.join(spec['out_dir'], c['out'])
        log = out[:-4] + '.log'
        if os.path.exists(out):
            print('done already', out, flush=True)
            continue
        if not os.path.exists(c['ref']):
            print('no reference yet', c['ref'], flush=True)
            continue
        t0 = time.time()
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                ppgap2.run(c['tag'], c['pir'], c['q'], c['noise'], c['mode'], c['ref'], out, rec=c.get('rec', False),
                           work=spec['work'])
            status = 'ok'
        except Exception:
            buf.write(traceback.format_exc())
            status = 'error'
        open(log, 'w').write(buf.getvalue())
        tail = [l for l in buf.getvalue().splitlines() if 'reproduced' in l or 'equal' in l or 'check' in l or 'Error' in l]
        print('%s %s %.0fs | %s' % (status, os.path.basename(out), time.time() - t0, ' | '.join(tail)), flush=True)


if __name__ == '__main__':
    main()
