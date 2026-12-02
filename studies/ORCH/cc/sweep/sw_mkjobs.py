"""Queue sweep chunks, one job file per seed, seeds never reused.
    python3 sw_mkjobs.py train <family> <p> <count> [rank] [start]     decoded at the swplan q grid (or Q=q,q,... env)
    python3 sw_mkjobs.py ho <family> <p> <count> [rank] [start]        decoded at the tuned q (qtune/<family>_<p>.json)
Training seeds start at 140001 and held-out seeds at 150001 (swplan.py). Every queued seed goes into seeds_<mode>.txt
next to this script, and a seed already listed in either ledger, or in studies/ORCH/cc/seeds.txt, is skipped. A held-out
job also needs checks/<family>_<p>.ok, written once the circuit passes the five checks. Job names start with
START (default 2300000000) + 10 * i + rank, so families queued with different ranks run interleaved."""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import swplan as S  # noqa: E402
from swrun import BASE, pir_of  # noqa: E402


def used():
    out = set()
    for f in (HERE + '/seeds_train.txt', HERE + '/seeds_ho.txt', HERE + '/../seeds.txt'):
        if os.path.exists(f):
            for line in open(f):
                if line.strip() and not line.startswith('#'):
                    out.add(int(line.split()[0]))
    return out


def main():
    mode, fam, p, count = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    rank = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    start = int(sys.argv[6]) if len(sys.argv) > 6 else 2300000000
    if fam not in S.families(p):
        sys.exit('%s does not run at p = %s (swplan.families)' % (fam, p))
    if not os.path.exists(pir_of(fam, p)):
        sys.exit('no circuit ' + pir_of(fam, p))
    if mode == 'train':
        qs = os.environ.get('Q', '').split(',') if os.environ.get('Q') else S.q_grid(fam, p)
        first = S.TRAIN_FIRST
    elif mode == 'ho':
        if not os.path.exists('%s/checks/%s_%s.ok' % (HERE, fam, p)):
            sys.exit('refused: %s at p = %s has not passed the checks (checks/%s_%s.ok)' % (fam, p, fam, p))
        t = json.load(open('%s/qtune/%s_%s.json' % (HERE, fam, p)))
        if t.get('edge'):
            sys.exit('refused: the tuned q of %s at p = %s sits at the grid edge, extend the grid first' % (fam, p))
        qs = [t['pick']]
        first = S.HO_FIRST
    else:
        sys.exit('mode is train or ho')
    u = used(); seeds = []; s = first
    while len(seeds) < count:
        if s not in u:
            seeds.append(s)
        s += 1
    queue = BASE + '/jobs/queue'
    os.makedirs(queue, exist_ok=True)
    stamp = time.strftime('%Y-%m-%d %H:%M')
    with open('%s/seeds_%s.txt' % (HERE, mode), 'a') as led:
        for i, s in enumerate(seeds):
            jid = '%d_SW_%s_%s_%s_s%d' % (start + 10 * i + rank, mode, fam, p, s)
            job = {'id': jid, 'cwd': '{PROTOSIM}',
                   'steps': [['python', '{DATA}/ORCH/cc/sweep/swrun.py', mode, fam, p, str(s), ','.join(qs)]]}
            tmp = '%s/.%s.tmp' % (queue, jid)
            with open(tmp, 'w') as f:
                json.dump(job, f, indent=1)
            os.replace(tmp, '%s/%s.json' % (queue, jid))
            led.write('%d %s %s %s %s q%s\n' % (s, mode, fam, p, stamp, ','.join(qs)))
    print('queued %d %s %s p=%s chunks, seeds %d-%d, q %s' % (len(seeds), mode, fam, p, seeds[0], seeds[-1], ','.join(qs)))


if __name__ == '__main__':
    main()
