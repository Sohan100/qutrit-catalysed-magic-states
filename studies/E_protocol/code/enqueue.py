# enqueue.py <bundle.json> <queue_dir>: write each job of a {name: job} bundle to queue_dir/<name>.json atomically
import json, os, sys
b = json.load(open(sys.argv[1])); q = sys.argv[2]
for name, job in sorted(b.items()):
    tmp = os.path.join(q, '..', 'E_tmp_' + name + '.part')
    with open(tmp, 'w') as f:
        json.dump(job, f)
    os.replace(tmp, os.path.join(q, name + '.json'))
    print('queued', name)
