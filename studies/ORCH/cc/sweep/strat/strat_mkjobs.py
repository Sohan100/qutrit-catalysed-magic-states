"""Queue fault-order (strat) chunks of the p sweep. Seeds come from this folder's ledger seeds_strat.txt, starting at
FIRST and skipping every seed listed in any seeds*.txt under data/ and every _s<seed> in a job file name under jobs/
(never reused). On Nov 17 the highest seed in any ledger was 500323 (LADDER).
    python strat_mkjobs.py <family sd6P|siP> <p> <K[,K...]> <count> <shots[,shots...]> [--start JOBNUM] [--dry]
count chunks per K, with the shots of the same position (one value applies to every K).
Job files go to BASE/jobs/queue, named <JOBNUM>_ST_<family>_<p>_k<K>_s<seed>.json (lower numbers run first)."""
import glob, json, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..'))
DATA = BASE + '/studies'
LEDGER = HERE + '/seeds_strat.txt'
FIRST = 600001


# Walking data/ takes hours on a slow NFS day, so the ledgers are named: every seeds*.txt that a find to depth 4 listed
# on Nov 17, plus the cultivation-volume ledger one level deeper. Their highest seed was 500323 (LADDER), far below
# FIRST. Add a ledger here when a new study keeps one.
LEDGERS = ['ORCH/cc/seeds.txt', 'ORCH/cc/sweep/seeds_train.txt', 'ORCH/cc/sweep/seeds_ho.txt',
           'ORCH/cc/sweep/seeds_cult.txt', 'ORCH/cc/sweep/cultvol/seeds.txt', 'LADDER/seeds.txt',
           'BB/pass72/seeds.txt', 'BB/pass72b/seeds.txt', 'BB/pass72b/review/seeds.txt', 'BB/soft2/seeds.txt']


def ledgers():
    return [LEDGER] + [DATA + '/' + f for f in LEDGERS]


def used():
    out = set()
    for f in set(ledgers()):
        if not os.path.isfile(f):
            continue
        for line in open(f):
            w = line.split()
            if w and w[0].isdigit():
                out.add(int(w[0]))
    for f in glob.glob(BASE + '/jobs/*/*.json'):
        out |= {int(m) for m in re.findall(r'_s(\d+)', os.path.basename(f))}
    return out


def main():
    a = sys.argv[1:]
    dry = '--dry' in a
    start = int(a[a.index('--start') + 1]) if '--start' in a else 2500000000
    fam, p, count = a[0], a[1], int(a[3])
    ks = [int(x) for x in a[2].split(',')]
    sh = a[4].split(',')
    sh = sh * len(ks) if len(sh) == 1 else sh
    if len(sh) != len(ks):
        sys.exit('give one shots value or one per K')
    u = used(); work = []; s = FIRST
    for k, shots in zip(ks, sh):
        for _ in range(count):
            while s in u:
                s += 1
            work.append((k, shots, s)); u.add(s)
    for i, (k, shots, s) in enumerate(work):
        jid = '%d_ST_%s_%s_k%d_s%d' % (start + i, fam, p, k, s)
        job = {'id': jid, 'cwd': '{PROTOSIM}',
               'steps': [['python', '{DATA}/ORCH/cc/sweep/strat/stratrun.py', fam, p, str(k), str(s), shots]]}
        print(('dry ' if dry else '') + jid)
        if dry:
            continue
        with open(LEDGER, 'a') as led:
            led.write('%d strat %s %s k%d %s shots%s\n' % (s, fam, p, k, time.strftime('%Y-%m-%d %H:%M'), shots))
        tmp = '%s/jobs/queue/.%s.tmp' % (BASE, jid)
        json.dump(job, open(tmp, 'w'), indent=1)
        os.replace(tmp, '%s/jobs/queue/%s.json' % (BASE, jid))


if __name__ == '__main__':
    main()
