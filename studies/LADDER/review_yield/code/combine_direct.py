"""Pool the direct-mode chunks of check 1 and compare B_direct = -ln(Y)/p with the census B.
    python3 combine_direct.py <dir with *.sum.json> <census.json> [out.json]"""
import glob, json, math, os, sys
from collections import defaultdict
d, cen = sys.argv[1], json.load(open(sys.argv[2]))['points']
pts = defaultdict(list)
for f in sorted(glob.glob(os.path.join(d, '*.sum.json'))):
    s = json.load(open(f))
    pts[(s['name'], s['noise'], s['p'])].append(s)
out = {}
for (name, noise, p), ss in sorted(pts.items()):
    c = cen['%s_%s' % (name, noise)]
    N = sum(s['N'] for s in ss)
    kept = sum(s['kept'] for s in ss)
    ab = sum(s['counts']['aborted'] for s in ss)
    rej = N - kept
    Y = kept / N
    lnY = -math.log(Y)
    s_lnY = math.sqrt((1 - Y) / (N * Y))
    B = lnY / p
    sB = s_lnY / p
    C = c['second_order_fit']['C']
    Bc = B - C * p
    parts = {}
    for key, n in (('ps', ab + sum(s['rej_ps_nonaborted'] for s in ss)), ('pass_rule', sum(s['rej_pass_rule'] for s in ss)),
                   ('final_syn', sum(s['rej_final_syn'] for s in ss)), ('lambda', sum(s['rej_lambda'] for s in ss))):
        # share of the rejections times B_direct, binomial error of the count
        parts[key] = dict(n=n, B=B * n / rej, err=B * math.sqrt(n) / rej, census=c['by_reason_exclusive'][key])
    fired = sum(s['nfired_total'] for s in ss)
    o = dict(name=name, noise=noise, p=p, chunks=len(ss), seeds=[s['seed'] for s in ss], N=N, kept=kept, aborted=ab,
             Y=Y, minus_lnY=lnY, B_direct=B, B_direct_err=sB, C_census_fit=C, B_direct_minus_Cp=Bc,
             B_census=c['B'], diff=Bc - c['B'], z=(Bc - c['B']) / sB, rel=(Bc / c['B'] - 1), rel_err=sB / c['B'],
             nf0_rows=sum(s['rows_nf0'] for s in ss), nf0_kept=sum(s['kept_nf0'] for s in ss),
             not_loaded=sum(s['not_loaded'] for s in ss), unsupported=sum(s['counts']['unsupported'] for s in ss),
             fired_per_shot=fired / N, sum_r=c['sum_rate_over_p'] * p, parts=parts)
    out['%s_%s' % (name, noise)] = o
    print('%-14s %-6s chunks %2d N %9d kept %9d Y %.6f  B_direct %7.1f +- %4.1f (-Cp %5.2f) census %7.1f  diff %+6.1f  z %+5.1f  rel %+.2f%% +- %.2f%%'
          % (name, noise, len(ss), N, kept, Y, B, sB, C * p, c['B'], Bc - c['B'], o['z'], 100 * o['rel'], 100 * o['rel_err']))
    print('      fired/shot %.6f (sum r %.6f), nf=0 rows kept %d/%d, unsupported %d' % (o['fired_per_shot'], o['sum_r'],
          o['nf0_kept'], o['nf0_rows'], o['unsupported']))
    for k, v in parts.items():
        print('      %-10s n %6d  B %7.1f +- %4.1f  census %7.1f  z %+5.1f' % (k, v['n'], v['B'], v['err'], v['census'],
              (v['B'] - v['census']) / v['err']))
if len(sys.argv) > 3:
    json.dump(out, open(sys.argv[3], 'w'), indent=1)
