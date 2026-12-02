"""Queue cultivation chunks for the sweep in p (GSJ's sampler through cultrun.py, 55 minutes each).
    python3 cult_mkjobs.py <noise uniform|SI1000> <d1> <p> <count>
Seeds start at 160001 and are never reused (ledger seeds_cult.txt). Outputs go to sweep/cult/<noise>_d<d1>_p<p>/.
Job names start at 2350000000, so they run before the sweep's chunks of our design (2400000000 and up)."""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
LEDGER = HERE + '/seeds_cult.txt'
FIRST = 160001


def main():
    noise, d1, p, count = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    assert noise in ('uniform', 'SI1000') and d1 in (3, 5)
    used = set()
    if os.path.exists(LEDGER):
        used = {int(l.split()[0]) for l in open(LEDGER) if l.strip()}
    seeds = []; s = FIRST
    while len(seeds) < count:
        if s not in used:
            seeds.append(s)
        s += 1
    out = '{DATA}/ORCH/cc/sweep/cult/%s_d%d_p%s' % (noise, d1, p)
    with open(LEDGER, 'a') as led:
        for s in seeds:
            jid = '%d_CULT_%s_d%d_p%s_s%d' % (2350000000 + s - FIRST, noise, d1, p, s)
            job = {'id': jid, 'cwd': '{DATA}/ORCH/cc/sweep',
                   'steps': [['tool', 'mkdir', out],
                             ['python', '{DATA}/ORCH/cc/sweep/cultrun.py', '--noise', noise, '--d1', str(d1), '--p', p,
                              '--seed', str(s), '--shots', '100000000000', '--max_seconds', '3300', '--out_dir', out,
                              '>', '%s/%s_d%d_p%s_s%d.log' % (out, noise, d1, p, s)]]}
            q = BASE + '/jobs/queue'
            json.dump(job, open('%s/.%s.tmp' % (q, jid), 'w'), indent=1)
            os.replace('%s/.%s.tmp' % (q, jid), '%s/%s.json' % (q, jid))
            led.write('%d %s %d %s %s\n' % (s, noise, d1, p, time.strftime('%Y-%m-%d %H:%M')))
    print('queued %d cultivation chunks %s d1=%d p=%s, seeds %d-%d' % (count, noise, d1, p, seeds[0], seeds[-1]))


if __name__ == '__main__':
    main()
