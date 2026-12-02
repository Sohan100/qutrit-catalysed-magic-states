"""Queue held-out chunks of a final design, one job file per seed, seeds never reused.

    python3 cc_mkjobs.py DESIGN FIRST_SEED COUNT [RANK] [START]

Seeds below 130101 belong to earlier work (HANDOFF.md, "Seeds already used"). Every queued seed goes into seeds.txt
next to this script, and a seed already listed there is refused. Workers take jobs in name order, and a job's name
starts with 2000000000 + 10 * (seed - FIRST_SEED) + RANK, so designs queued with different ranks run interleaved.
START (default 2000000000) replaces that first number, so a later batch can wait behind an earlier one.
"""
import json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cc_run import BASE, DESIGNS  # noqa: E402

LEDGER = HERE + '/seeds.txt'
FIRST_FREE = 130101


def main():
    key, first, count = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rank = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    start = int(sys.argv[5]) if len(sys.argv) > 5 else 2000000000
    if key not in DESIGNS:
        sys.exit('unknown design %s (known: %s)' % (key, ', '.join(DESIGNS)))
    used = set()
    if os.path.exists(LEDGER):
        for line in open(LEDGER):
            if line.strip() and not line.startswith('#'):
                used.add(int(line.split()[0]))
    seeds = list(range(first, first + count))
    bad = [s for s in seeds if s < FIRST_FREE or s in used]
    if bad:
        sys.exit('refused: seeds already used or below %d: %s' % (FIRST_FREE, bad[:10]))
    queue = BASE + '/jobs/queue'
    os.makedirs(queue, exist_ok=True)
    stamp = time.strftime('%Y-%m-%d %H:%M')
    with open(LEDGER, 'a') as led:
        for s in seeds:
            jid = '%d_CC_%s_s%d' % (start + 10 * (s - first) + rank, key, s)
            job = {'id': jid, 'cwd': '{PROTOSIM}', 'steps': [['python', '{DATA}/ORCH/cc/cc_run.py', key, str(s)]]}
            tmp = '%s/.%s.tmp' % (queue, jid)
            with open(tmp, 'w') as f:
                json.dump(job, f, indent=1)
            os.replace(tmp, '%s/%s.json' % (queue, jid))
            led.write('%d %s %s\n' % (s, key, stamp))
    print('queued %d %s chunks, seeds %d-%d' % (len(seeds), key, seeds[0], seeds[-1]))


if __name__ == '__main__':
    main()
