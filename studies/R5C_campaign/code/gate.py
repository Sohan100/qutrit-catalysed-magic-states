"""R5C gate (worker job CMP 45): waits for the template tests, then releases or holds campaign jobs.
    python gate.py [--dry] [--max_hours 6]
Set-2 production jobs wait in @QCAT_ROOT@/studies/R5C_campaign/hold/set2 and go back to jobs/queue (same names, so the same
priority) when the pass part of their test chunk ran (points or pool file written). A set-3 design whose test at a new
p failed has that block's jobs moved from jobs/queue to hold/set3_<p>. Any error releases every held job (the campaign
must not stall), and every decision lands in hold/gate_log.txt."""
import glob, json, os, re, sys, time
ROOTS = ('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat'))
H = next(r for r in ROOTS if os.path.isdir(r + '/studies'))
J, R5 = H + '/jobs', H + '/studies/R5C_campaign'
HOLD = R5 + '/hold'
LOG = HOLD + '/gate_log.txt'
NOI = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6'}
DX = {'dev17l': 'dev17lrx', 'dev22q': 'dev22qrx', 'dev18j': 'dev18jrx', 'dev22j': 'dev22jrx', 's3a': 's3a', 's3as': 's3asrx'}
BLOCK = {'0.002': (20000, 29999), '0.0003': (30000, 39999), '0.0001': (40000, 49999)}


def log(msg, dry):
    line = time.strftime('%Y-%m-%d %H:%M:%S ') + msg
    print(line, flush=True)
    if not dry:
        os.makedirs(HOLD, exist_ok=True)
        open(LOG, 'a').write(line + '\n')


def finished(suffix):
    """None while the job is queued or running, else 'done' or 'failed'"""
    for d in ('done', 'failed'):
        if glob.glob('%s/%s/*_CMP_%s.json' % (J, d, suffix)):
            return d
    return None


def s3_ok(d, p, seed):
    W = '%s/test/%s_%s_%s' % (R5, d, NOI[d], p)
    pts = '%s/points_%s_%s_%s_s%d.json' % (W, d, NOI[d], p, seed)
    if not os.path.exists(pts):
        return False, 'no points file'
    arms = json.load(open(pts)).get('arms', {})
    errs = glob.glob('%s/%s.%s.%s.s%d.*.err' % (W, DX[d], NOI[d], p, seed))
    need = {'dev17l': ['grow:ZM+C'], 'dev22q': ['pass:CD', 'grow:ZM+C'], 'dev18j': ['pass:P4m', "grow:ZM+C'"],
            'dev22j': ['pass:P4m+D', "grow:ZM+C'"], 's3a': ['P5X+A3'], 's3as': ['CAND+A3']}[d]
    miss = [a for a in need if a not in arms]
    if miss or errs:
        return False, 'missing arms %s, stage errors %s' % (miss, [os.path.basename(e) for e in errs])
    return True, 'arms %s' % sorted(arms)


def set2_ok(design, noise, p, seed):
    W = '%s/%s_%s_%s' % (R5, design, noise, p)
    st = '%s/ch/%s.%s.%s.s%d' % (W, design, noise, p, seed)
    pas = os.path.exists('%s/points_s2k_%s_%s_s%d.json' % (W, noise, p, seed)) if design == 's2k' else os.path.exists(st + '.pool.json')
    ho = os.path.exists('%s/z2g/%s.%s.%s.s%d.h%d.npz' % (W, design, noise, p, seed, seed))
    return pas, ho


def release(pattern, dry):
    n = 0
    for f in sorted(glob.glob('%s/set2/%s' % (HOLD, pattern))):
        if not dry:
            os.replace(f, '%s/queue/%s' % (J, os.path.basename(f)))
        n += 1
    return n


def hold_block(design, p, dry):
    lo, hi = BLOCK[p]
    n = 0
    os.makedirs('%s/set3_%s' % (HOLD, p), exist_ok=True)
    for f in glob.glob('%s/queue/18*_CMP_%s_%s_s*.json' % (J, design, p)):
        N = int(os.path.basename(f)[:10]) - 1800000000
        if lo <= N <= hi:
            if not dry:
                try:
                    os.replace(f, '%s/set3_%s/%s' % (HOLD, p, os.path.basename(f)))
                except OSError:
                    continue          # claimed by the worker in the meantime
            n += 1
    return n


def main():
    dry = '--dry' in sys.argv
    tmax = 3600 * (float(sys.argv[sys.argv.index('--max_hours') + 1]) if '--max_hours' in sys.argv else 6.0)
    t0 = time.time()
    s2 = {  # test suffix -> (design, noise, p, seed, held job patterns released when the pass part ran)
        'test_s2k_SI1000_0.001_s86150': ('s2k', 'SI1000', '0.001', 86150, ['*_CMP_s2k_*_0.001_*', '*_CMP_s2k_*_0.0005_*']),
        'test_s2k_SD6_0.0001_s86999': ('s2k', 'SD6', '0.0001', 86999, ['*_CMP_s2k_*_0.0003_*', '*_CMP_s2k_*_0.0001_*', '*_CMP_z2g_s2k_*']),
        'test_s2qj_SI1000_0.001_s87150': ('s2qj', 'SI1000', '0.001', 87150, ['*_CMP_s2qj_*_0.001_*', '*_CMP_s2qj_*_0.0005_*']),
        'test_s2qj_SD6_0.0003_s87900': ('s2qj', 'SD6', '0.0003', 87900, ['*_CMP_s2qj_*_0.0003_*', '*_CMP_s2qj_*_0.0001_*']),
        'test_z2g_s2qj_SI1000_0.0005_s72201_h87300': (None, None, None, None, ['*_CMP_z2g_s2qj_*']),
    }
    s3 = {}
    for p, x in (('0.002', 499), ('0.0003', 599), ('0.0001', 699)):
        for d, b in (('dev17l', 80), ('dev22q', 81), ('dev18j', 82), ('dev22j', 83), ('s3a', 84), ('s3as', 85)):
            s3['test_%s_%s_s%d%d' % (d, p, b, x)] = (d, p, int('%d%d' % (b, x)))
    pend2, pend3 = dict(s2), dict(s3)
    try:
        while (pend2 or pend3) and time.time() - t0 < tmax:
            for k in list(pend2):
                st = finished(k)
                if st is None:
                    continue
                design, noise, p, seed, pats = pend2.pop(k)
                if design is None:      # the Z2G-only test
                    ok = st == 'done' and bool(glob.glob(R5 + '/s2qj_SI1000_0.0005/z2g/s2qj.SI1000.0.0005.s72201.h87300.npz'))
                    pas, ho = ok, ok
                else:
                    pas, ho = set2_ok(design, noise, p, seed)
                n = sum(release(pt, dry) for pt in pats) if pas else 0
                log('%s: job %s, pass part %s, hand-off %s, released %d held jobs' % (k, st, pas, ho, n), dry)
            for k in list(pend3):
                st = finished(k)
                if st is None:
                    continue
                d, p, seed = pend3.pop(k)
                ok, why = s3_ok(d, p, seed)
                n = 0 if ok else hold_block(d, p, dry)
                log('%s: job %s, %s, %s%s' % (k, st, 'ok' if ok else 'FAILED', why, '' if ok else ', moved %d jobs to hold/set3_%s' % (n, p)), dry)
            if dry:
                break
            if pend2 or pend3:
                time.sleep(60)
        if pend2:
            n = sum(release(pt, dry) for _, (_, _, _, _, pats) in pend2.items() for pt in pats)
            log('tests not finished after %.1f h: %s, released %d held jobs anyway' % ((time.time() - t0) / 3600, sorted(pend2), n), dry)
    except Exception as e:
        n = release('*', dry)
        log('gate error %r: released all %d held jobs' % (e, n), dry)
        raise


if __name__ == '__main__':
    main()
