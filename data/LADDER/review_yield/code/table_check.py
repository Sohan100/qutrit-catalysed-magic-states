"""Check 3: recompute the yield table and the C fits of CENSUS.md from an ana.py json and census.json."""
import json, math, sys
ana = json.load(open(sys.argv[1]))
cen = json.load(open(sys.argv[2]))['points']
rows = []
for key, m in sorted(ana.items(), key=lambda kv: (kv[1]['noise'], kv[1]['name'], kv[1]['p'])):
    k = '%s_%s' % (m['name'], m['noise'])
    if k not in cen or m["p"] not in (2e-4, 5e-4, 1e-3, 2e-3):
        continue
    B = cen[k]['B']; p = m['p']; N = m['N']; Y = m['db'][0]['Y']
    n = round(Y * N)
    Yp = math.exp(-B * p)
    sY = math.sqrt(Y * (1 - Y) / N)
    rows.append(dict(key=k, p=p, N=N, chunks=m['chunks'], Y=Y, Yp=Yp, rel=Y / Yp - 1, srel=sY / Yp, z=(Y - Yp) / sY,
                     Cp=(-math.log(Y) - B * p) / p ** 2, sCp=math.sqrt((1 - Y) / (N * Y)) / p ** 2, n=n))
print('%-16s %7s %8s %3s %9s %9s %8s %7s %6s %8s %7s' % ('point', 'p', 'N', 'ch', 'Y', 'e^-Bp', 'rel', 'sig', 'z', 'C_p', 'sC_p'))
for r in rows:
    print('%-16s %7g %8d %3d %9.5f %9.5f %+7.2f%% %6.2f%% %+6.1f %8.0f %7.0f' % (r['key'], r['p'], r['N'], r['chunks'], r['Y'],
          r['Yp'], 100 * r['rel'], 100 * r['srel'], r['z'], r['Cp'], r['sCp']))
print()
print('C fits (weighted mean of C_p); all p, and p >= 5e-4 only; chi2; error scaled by sqrt(chi2/ndf)')
for k in sorted(set(r['key'] for r in rows)):
    for lab, sel in (('all p', lambda r: True), ('p>=5e-4', lambda r: r['p'] >= 5e-4)):
        pts = [r for r in rows if r['key'] == k and sel(r)]
        w = [1 / r['sCp'] ** 2 for r in pts]
        C = sum(a * r['Cp'] for a, r in zip(w, pts)) / sum(w)
        sC = 1 / math.sqrt(sum(w))
        chi0 = sum((r['Cp'] / r['sCp']) ** 2 for r in pts)
        chiC = sum(((r['Cp'] - C) / r['sCp']) ** 2 for r in pts)
        ndf = len(pts) - 1
        sc = sC * math.sqrt(max(chiC / ndf, 1)) if ndf else float('nan')
        cf = cen[k].get('second_order_fit') or {}
        print('%-16s %-8s n=%d C %7.0f +- %4.0f (scaled %4.0f)  chi2 %6.1f/%d -> %5.1f/%d   census: %s' % (
            k, lab, len(pts), C, sC, sc, chi0, len(pts), chiC, ndf,
            ('%.0f +- %.0f, %.1f -> %.1f, ndf %d' % (cf['C'], cf['C_err'], cf['chi2_first_order'], cf['chi2_with_C'], cf['ndf'])) if cf else '-'))
