"""Direct-MC summary of hand-off chunks (agent G12), with the helpers of c25/dmc (no models).

    python3 summarize.py <design> <noise> <p> [rule ...]        design: s2k | s2qj | set1_baseline
    python3 summarize.py --all [out.json]                       every point with hand-off chunks, both rules

Collects @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/<design>.<noise>.<p>.s<seed>.npz and builds dmc_lib.Point objects with
est = <rule>_est (pass score + target score), bad = 1 - F and N_total = the sum of the chunks' pass attempts.  It
prints the all-accepted point (the loosest cut), the points at yields 10% and 1% where the protocol reaches them, the
pass alone on the same chunks ('pass'), the hand-off rejection by component and the volume per accepted output:
    V = (N_total EV_pass + sum over pass-OK shots of (Vmain + ncat V_cat) / TPR) / N_acc,
with EV_pass the pass's volume per attempt (s2/prod <chunk>.jsonl.volf.json or .vol.json for set 2, factories
included for 2a, c25/prod set1.<noise>.<p>.s<seed>.vol.json for set 1) and the hand-off counted up to the rule's first
rejecting event."""
import glob, json, os, re, sys
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc')
from dmc_lib import Point, fmt

OUT = os.environ.get('HANDOFF_OUT', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff')
S = '@QCAT_ROOT@/root/tmp/claude-0/scratch'


def pass_ev(design, noise, p, seed):
    if design == 'set1_baseline':
        f = '%s/c25/prod/set1.%s.%s.s%s.vol.json' % (S, noise, p, seed)
        return json.load(open(f))['EV_rounds'] if os.path.exists(f) else None
    for d in (S + '/c25/prod', S + '/s2/prod'):
        for suf in ('.jsonl.volf.json', '.jsonl.vol.json'):
            f = '%s/%s.%s.%s.s%s%s' % (d, design, noise, p, seed, suf)
            if os.path.exists(f):
                return json.load(open(f))['EV_rounds']
    return None


def load(design, noise, p, rule):
    files = sorted(glob.glob('%s/%s.%s.%s.s*.npz' % (OUT, design, noise, p)))
    est, bad, nt, nok, comp = [], [], 0, 0, dict(src=0, cat=0, any=0)
    Vtot = 0.0; Vh = 0.0; vok = True; meta = {}
    for f in files:
        z = np.load(f)
        seed = re.search(r'\.s(\d+)\.npz$', f).group(1)
        n_total = int(z['n_total'])
        nt += n_total
        ev = pass_ev(design, noise, p, seed)
        if ev is None:
            vok = False
        else:
            Vtot += n_total * ev
        if 'compact' in z.files:
            n_ok = int(z['n_ok'])
            if rule == 'pass':
                e = np.zeros(n_ok); b = np.zeros(n_ok); b[:len(z['pass_bad'])] = z['pass_bad']
            else:
                e = z[rule + '_est'].astype(float); b = z[rule + '_bad'].astype(float)
            comp['src'] += int(z['n_ps_src']); comp['cat'] += int(z['n_ps_cat']); comp['any'] += int(z['n_ps_any'])
            if rule != 'pass':
                vm = float(z[rule + '_Vmain_sum']); nc = float(z[rule + '_ncat_sum'])
        else:
            n_ok = len(z['idx'])
            if rule == 'pass':
                e = z['est_pass0']; b = 1 - z['F_pass0']
            else:
                e = z[rule + '_est']; b = 1 - np.nan_to_num(z[rule + '_F'], nan=1.0)
                vm = float(z[rule + '_Vmain'].sum()); nc = float(z[rule + '_ncat'].sum())
            comp['src'] += int(z['ps_src'].sum()); comp['cat'] += int(z['ps_cat'].sum())
            comp['any'] += int((z['ps_src'] | z['ps_cat']).sum())
        if rule != 'pass':
            h = (vm + nc * float(z['V_cat_ticks'])) / float(z['TPR'])
            Vtot += h; Vh += h
            meta = dict(r=int(z['r']), d_eff=int(z['d_eff']), cat_key=str(z['cat_key']))
        nok += n_ok
        ok = np.isfinite(e)
        est.append(e[ok]); bad.append(b[ok])
    if not files:
        return None, [], None
    info = dict(n_ok=nok, comp=comp, V_total=Vtot if vok else None, V_handoff_per_ok=Vh / max(1, nok), **meta)
    return Point(np.concatenate(est), np.concatenate(bad), nt), files, info


def row(pt, info, r):
    if r is None:
        return None
    d = dict(n_acc=r['n_acc'], A=r['A'], k=r['k'], P=r['P'], P_lo=r['P_lo'], P_hi=r['P_hi'], cut=r['cut'],
             UL=(r['k'] == 0))
    d['V_per_output'] = info['V_total'] / r['n_acc'] if info and info.get('V_total') else None
    return d


def point_summary(design, noise, p, rules=('pass', 'simple', 'better')):
    out = {}
    for rule in rules:
        pt, files, info = load(design, noise, p, rule)
        if pt is None:
            return None
        out[rule] = dict(files=[os.path.basename(f) for f in files], N_total=pt.n_total, n_pass_ok=info['n_ok'],
                         comp=info['comp'], V_handoff_per_pass_ok=info['V_handoff_per_ok'],
                         r=info.get('r'), d_eff=info.get('d_eff'), cat_key=info.get('cat_key'),
                         loosest=row(pt, info, pt.all()),
                         Y10=row(pt, info, pt.at_yield(0.1)), Y1=row(pt, info, pt.at_yield(0.01)))
    return out


def show(design, noise, p, res):
    for rule, o in res.items():
        print('%s %s p=%s rule=%s: %d chunks, N_total %d, pass-OK %d%s' % (
            design, noise, p, rule, len(o['files']), o['N_total'], o['n_pass_ok'],
            '' if rule == 'pass' else ', r %s, cats %s' % (o['r'], o['cat_key'])))
        if rule != 'pass':
            c = o['comp']; n = max(1, o['n_pass_ok'])
            print('   hand-off rejection among pass-OK shots: source rounds %.4f, cat parities %.4f, either %.4f; '
                  'hand-off volume %.0f qubit-rounds per pass-OK attempt' % (
                      c['src'] / n, c['cat'] / n, c['any'] / n, o['V_handoff_per_pass_ok']))
        for lab in ('loosest', 'Y10', 'Y1'):
            r = o[lab]
            if r is None:
                print('   %-8s: not reached' % lab)
                continue
            s = ('A %.4g, k %d, P < %.2e (90%% UL)' % (r['A'], r['k'], r['P_hi'])) if r['UL'] else \
                ('A %.4g, k %d, P %.2e [%.1e, %.1e]' % (r['A'], r['k'], r['P'], r['P_lo'], r['P_hi']))
            v = r['V_per_output']
            print('   %-8s: N_acc %d, %s, cut %.3g, volume per output %s' % (
                lab, r['n_acc'], s, r['cut'], ('%.3g' % v) if v else '-'))


def main():
    if sys.argv[1] == '--all':
        res = {}
        for design in ('s2k', 's2qj', 'set1_baseline'):
            for noise in ('SI1000', 'SD6'):
                ps = set()
                for f in glob.glob('%s/%s.%s.*.s*.npz' % (OUT, design, noise)):
                    m = re.match(r'%s\.%s\.(.+)\.s\d+\.npz$' % (design, noise), os.path.basename(f))
                    ps.add(m.group(1))
                for p in sorted(ps, key=float):
                    o = point_summary(design, noise, p)
                    if o:
                        res['%s %s %s' % (design, noise, p)] = o
                        show(design, noise, p, o)
        if len(sys.argv) > 2:
            json.dump(res, open(sys.argv[2], 'w'), indent=1, default=float)
        return
    design, noise, p = sys.argv[1], sys.argv[2], sys.argv[3]
    rules = sys.argv[4:] or ['pass', 'simple', 'better']
    o = point_summary(design, noise, p, rules)
    if o is None:
        print('no chunks')
        return
    show(design, noise, p, o)


if __name__ == '__main__':
    main()
