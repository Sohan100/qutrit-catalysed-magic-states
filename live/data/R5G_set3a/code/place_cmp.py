"""R5G_set3a: growth placement (off2d against the corner placement) on the same production-accepted pass shots, from
two g3a_points.py --prod-only outputs.  Unpaired in the growth stage (growth re-simulated): conditional binomial tests
at fixed Y and on the failures over all grown shots.   python3 place_cmp.py <base.json> <off2d.json> <out.json>"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r5lib as L
a, b = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
assert a['chunks'] == b['chunks'], 'different chunk sets'
out = dict(chunks=a['chunks'], nt=a['nt'])
N = a['info']['n_prod']
for arm, key in (('G:prod', 'growth_fail_prod_all'), ('G:ZM', 'growth_fail_ZM_all')):
    k0, k1 = a['info'][key], b['info'][key]
    t = {Y: dict(k0=x['k'], n0=x['n'], k1=b['arms'][arm]['at_y'][Y]['k'], n1=b['arms'][arm]['at_y'][Y]['n'],
                 p=L.binom2(x['k'], x['n'], b['arms'][arm]['at_y'][Y]['k'], b['arms'][arm]['at_y'][Y]['n']))
         for Y, x in a['arms'][arm]['at_y'].items() if Y in b['arms'][arm]['at_y']}
    y5a, y5b = a['arms'][arm]['y_at_p'].get('1e-05'), b['arms'][arm]['y_at_p'].get('1e-05')
    y3a, y3b = a['arms'][arm]['y_at_p'].get('3e-06'), b['arms'][arm]['y_at_p'].get('3e-06')
    out[arm] = dict(all=dict(k0=k0, k1=k1, n=N, p=L.binom2(k0, N, k1, N)), at_y=t, y5=(y5a, y5b), y3=(y3a, y3b))
    print('%s: failures over all %d grown shots %d -> %d (p=%.2g) | Y@1e-5 %s -> %s | Y@3e-6 %s -> %s' % (
        arm, N, k0, k1, out[arm]['all']['p'], '%.4f (%d)' % (y5a['Y'], y5a['k']) if y5a else '-', '%.4f (%d)' % (y5b['Y'], y5b['k']) if y5b else '-',
        '%.4f (%d)' % (y3a['Y'], y3a['k']) if y3a else '-', '%.4f (%d)' % (y3b['Y'], y3b['k']) if y3b else '-'))
    print('    ' + L.fmt_unp(t))
json.dump(out, open(sys.argv[3], 'w'), indent=1, default=float)
