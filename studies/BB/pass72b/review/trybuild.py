"""Reviewer: try to build knob variants (build only) into review/tmp/var/try and print sizes and the phases."""
import json, os, sys, traceback
P72 = '@QCAT_ROOT@/studies/BB/pass72b'
sys.path.insert(0, P72 + '/code')
import patch72  # noqa: F401  (zevery rounds wait for colz ancillas)
import mkpir
od = P72 + '/review/tmp/var/try'
os.makedirs(od, exist_ok=True)
for name, over in json.loads(sys.argv[2]):
    try:
        path, meta = mkpir.build(sys.argv[1], '0.001', name, over, outdir=od)
        w = meta['written']
        ph = {x['name']: x for x in meta['phases']}
        print(name, 'OK ticks', w['ntick'], 'nloc', w['nloc'], 'cat_life', ph['final_check']['t1'] - ph['catalyst_prep']['t0'],
              [(q['name'], q['t0'], q['t1']) for q in meta['phases'] if 'round' in q['name']])
    except Exception as e:
        print(name, 'FAIL', repr(e)[:300])
