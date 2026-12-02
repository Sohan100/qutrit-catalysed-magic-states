import json
F=json.load(open('review_fits/snapshot/fits.json'))
A=json.load(open('review_fits/snapshot/ana.json'))
print(sorted(F.keys()))
for k in ['o7c33_SD6','cult_d3_SD6','cult_d5_SD6','o9c33_SD6']:
    e=F[k]; print(k, e.get('pwin'), e['p'], e['N'])
    print('  keys', list(e.keys()), list(e['cuts'].keys()))
    for u in ['1','2']:
        c=e['cuts'][u]; print('  u',u,'n',c['n'],'k',c['k'],'fit',c.get('fit'))
for k in sorted(A.keys()):
    r=A[k]; print(k, r['N'], r['chunks'], 'Ymax %.5f'%r['db'][0]['Y'])
