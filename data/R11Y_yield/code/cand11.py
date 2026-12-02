"""R11Y candidate chunk = base chunk (current design, processed) + rows that change under the candidate.
Step 'prep': compare the candidate's abort=0 record with the base record (the engine draws per shot, so a shot that the
candidate's changes do not touch is identical), and write the union record (base rows, new versions of changed rows,
newly kept rows) and the subset of rows to process.
    python3 cand11.py prep <base tag> <cand all jsonl> <pir> <out tag> <rules>
rules: comma list of SF1 | SF0 (flagged rows that pass the production rule (SF0: and a silent catalyst) are kept with
their flag bits cleared), PI (rows with a fired CPREP detector are kept, the preparation being information only).
Step 'hist': per-chunk hist (hist10 format, arms pass:C and grow:ZM+C) of the candidate.
    python3 cand11.py hist <base tag> <base growth stem> <out tag> <out growth stem> <out.json>"""
import sys, os, json, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code'); sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code/stack10')
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def jl(p):
    return p if os.path.exists(p) else p + '.gz'
KEYS = ('det', 'fx', 'fz', 'fin', 'psi', 'lam', 'fs0')


def prep(base, cand, pir, out, rules):
    from post.soft import pir_det_tags
    from post.softcat import CatalystSeries
    from post.decoders import CatalystFinal
    rules = set(rules.split(','))
    tags = pir_det_tags(pir); nd = max(tags) + 1
    flag = set(j for j in range(nd) if ('CPF' in tags[j] or 'FLAG' in tags[j]))
    cprep = set(j for j in range(nd) if 'CPREP' in tags[j] and 'PS' in tags[j])
    cat = np.array([j for j in range(nd) if 'CAT' in tags[j]])
    cser = CatalystSeries(pir)
    cf = CatalystFinal(json.load(open(pir[:-4] + '.meta.json'))['meta']['catalyst'])
    B = {}
    border = []
    for l in op(jl(base + '.jsonl')):
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            B[d['s']] = d; border.append(d['s'])
    same, changed, newk, flagged = [], [], [], []
    nt = 0
    for l in op(cand):
        d = json.loads(l); nt += 1
        dets = set(d.get('det', []))
        if d['s'] in B:
            b = B[d['s']]
            if all(b.get(k) == d.get(k) for k in KEYS):
                same.append(d['s'])
            else:
                changed.append(d)
            continue
        if dets & cprep:
            if 'PI' in rules:
                newk.append(d)
            continue
        if dets & flag:
            flagged.append(d)
            continue
        newk.append(d)            # base chunk lacks it (should not happen for identical PS sets)
    # flagged rows: production rule (TL2, zero final syndrome, raw lambda 1), SF0 also a silent catalyst
    add = []
    if flagged and ('SF1' in rules or 'SF0' in rules):
        D = np.zeros((len(flagged), nd), np.uint8)
        for i, d in enumerate(flagged):
            D[i, [j for j in d['det'] if not (j in cprep and 'PI' in rules)]] = 1
        lam, syn0 = cf.decode([d['fin'] for d in flagged], correct=False)
        prod = cser.accept_matrix2(D) & syn0 & (lam == 1)
        if 'SF0' in rules:
            prod &= ~D[:, cat].any(axis=1)
        sil = ~D[:, cat].any(axis=1)
        for i in np.flatnonzero(prod):
            d = flagged[i]
            d['r11y_flags'] = len(flag & set(d['det']))
            d['r11y_silent'] = bool(sil[i])
            d['det'] = [j for j in d['det'] if j not in flag]
            add.append(d)
    chg = {d['s'] for d in changed}
    with open(out + '.jsonl', 'w') as fo:
        n = 0
        for s in border:
            if s not in chg:
                fo.write(json.dumps(B[s]) + '\n'); n += 1
        sub = []
        for kind, lst in (('changed', changed), ('new', newk), ('flag', add)):
            for d in lst:
                fo.write(json.dumps(d) + '\n'); sub.append(dict(pos=n, s=d['s'], kind=kind, silent=d.get('r11y_silent', True))); n += 1
    eng = json.load(open(base + '.engine.json'))
    a = eng['agg']
    a['r11y'] = dict(rules=sorted(rules), base_rows=len(B), same=len(same), changed=len(changed), new=len(newk),
                     flagged=len(flagged), added=len(add), n_cand=nt)
    nrows = n
    a['counts'] = dict(accepted=0, completed=nrows, aborted=a['shots'] - nrows, unsupported=0, offline_fail=0)
    json.dump(eng, open(out + '.engine.json', 'w'))
    json.dump(dict(added=sub, base_rows=len(B), changed=sorted(chg)), open(out + '.added.json', 'w'))
    print(json.dumps(a['r11y']))


def hist(base, bgs, out, ogs, outf):
    import r2i_table as T
    import sb
    noise = os.path.basename(base).split('.')[1]
    r = T.load_chunk({'tag': base, 'out': bgs}, noise)
    sids = []
    for l in op(jl(base + '.jsonl')):
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            sids.append(d['s'])
    sids = np.array(sids)
    A = json.load(open(out + '.added.json'))
    chg = set(A['changed'])
    keep_ok = ~np.isin(sids[r['idx_ok']], list(chg))
    keep_rec = ~np.isin(sids[r['pass_rec']['idx']], list(chg))
    bins = {'pass:C': {}, 'grow:ZM+C': {}}
    sb.add_shots(bins['pass:C'], r['pass_prod']['key'][keep_ok], r['pass_prod']['bad'][keep_ok], True)
    sb.add_shots(bins['pass:C'], r['pass_rec']['key'][keep_rec], r['pass_rec']['bad'][keep_rec], True)
    sb.add_shots(bins['grow:ZM+C'], -r['grow_prod']['k1'][keep_ok], r['grow_prod']['bad1'][keep_ok], False)
    sb.add_shots(bins['grow:ZM+C'], -r['grow_rec']['k1'][keep_rec], r['grow_rec']['bad1'][keep_rec], False)
    npa = int(keep_ok.sum() + keep_rec.sum())
    # processed subset rows
    from r2i_table import zm
    t = np.load(out + '.t60s.npz')
    g = np.load(ogs + '.r2iG.npz')
    sub = {x['pos']: x for x in A['added']}
    assert np.array_equal(t['pos'], g['p_idx'])
    sf0 = os.environ.get('R11Y_SF0') == '1'
    mk = np.array([not (sf0 and sub[int(p_)]['kind'] == 'flag' and not sub[int(p_)].get('silent', True)) for p_ in t['pos']], bool)
    est = 0.75 * t['pwX'] + t['pwZ']
    sb.add_shots(bins['pass:C'], est[mk], (1 - t['F'])[mk], True)
    gZm, FZm = zm(g['p_F'], g['p_WpZ'], g['p_WtZ'], g['p_FZt'])
    sb.add_shots(bins['grow:ZM+C'], -np.minimum(g['p_gX'], gZm)[mk], (1 - FZm)[mk], False)
    npa += int(mk.sum())
    nrec = 0
    fails = []
    if os.path.exists(out + '.r2iC.npz') and 'r_F' in g.files:
        cz = np.load(out + '.r2iC.npz')
        if 'idx_rec' in cz.files and len(cz['idx_rec']):
            assert np.array_equal(cz['idx_rec'], g['r_idx'])
            sb.add_shots(bins['pass:C'], 0.75 * cz['pwX'] + cz['pwZ'] + cz['est_cat'], 1 - cz['F'], True)
            gZr, FZr = zm(g['r_F'], g['r_WpZ'], g['r_WtZ'], g['r_FZt'])
            gc = np.where(cz['est_cat'] > 0, -10.0 * np.log10(np.maximum(cz['est_cat'], 1e-300)), 999.0)
            sb.add_shots(bins['grow:ZM+C'], -np.minimum(np.minimum(g['r_gX'], gZr), gc), 1 - FZr, False)
            nrec = len(cz['idx_rec']); npa += nrec
            for i in np.flatnonzero(1 - FZr > 1e-6):
                fails.append(dict(kind='rec:' + sub[int(cz['idx_rec'][i])]['kind'], s=sub[int(cz['idx_rec'][i])]['s'],
                                  score=float(min(g['r_gX'][i], gZr[i], gc[i])), inf=float(1 - FZr[i])))
    for i in np.flatnonzero((1 - FZm > 1e-6) & mk):
        fails.append(dict(kind=sub[int(t['pos'][i])]['kind'], s=sub[int(t['pos'][i])]['s'],
                          score=float(min(g['p_gX'][i], gZm[i])), inf=float(1 - FZm[i])))
    vol = json.load(open((bgs if os.path.exists(bgs + '.r2iV.json') else base) + '.r2iV.json'))
    N = r['n_total']
    QR = sb.GROWTH_QR11 * (1.0 if noise == 'SI1000' else 2282.5 / 2285.909090909091)
    Vpass = N * vol['V_attempt_full']
    res = dict(noise=noise, D=11, W=sb.W, n_chunks=1, chunks=[os.path.basename(out)], n_total=N, n_cprep=0, arms={},
               r11y=dict(npa=npa, n_sub=len(t['pos']), n_rec_sub=nrec, fails=sorted(fails, key=lambda x: -x['score'])[:20]))
    for a, gr in (('pass:C', False), ('grow:ZM+C', True)):
        V = Vpass + (QR * npa if gr else 0.0)
        res['arms'][a] = dict(n_acc=int(sum(v[0] for v in bins[a].values())),
                              bins=[[int(b), int(v[0]), int(v[1]), float(v[2])] for b, v in sorted(bins[a].items())],
                              V=V, VR=V, logscale=not gr)
    json.dump(res, open(outf, 'w'))
    print(os.path.basename(out), 'npa', npa, 'subset', len(t['pos']), 'rec', nrec, 'subset failures', len(fails))


if __name__ == '__main__':
    if sys.argv[1] == 'prep':
        prep(*sys.argv[2:7])
    else:
        hist(*sys.argv[2:7])
