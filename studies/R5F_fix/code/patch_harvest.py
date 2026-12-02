"""R5F: make the R5F copy of R5C's harvest.py (md5 8434fdfe... in) with set 3a on R5G's stack (r5f3a.py).
    python3 patch_harvest.py <R5C harvest.py> <out harvest.py>"""
import hashlib, sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src).read()
assert hashlib.md5(s.encode()).hexdigest() == '8434fdfeff39c367991962e313f2a3aa', 'unexpected source version'
R = [
('"""R5C harvest (laptop: worker job or sandbox): pool every finished chunk per (design, noise, p) into\n@QCAT_ROOT@/studies/R5C_campaign/results/<key>.json.\n',
 '"""R5F_fix copy of R5C\'s harvest.py: set 3a on R5G\'s stack (r5f3a.py: s3arx with P5X, Gf growth and the D arm, s3as rx\nwith Gf growth, the production-circuit s3a chunks apart as design s3a_prod, set key 3a_prodcircuit). Output in\n@QCAT_ROOT@/studies/R5F_fix/results. Everything else as R5C\'s version:\nR5C harvest (laptop: worker job or sandbox): pool every finished chunk per (design, noise, p) into\n@QCAT_ROOT@/studies/R5C_campaign/results/<key>.json.\n'),
("OUT = R5 + '/results'\n", "OUT = DATA + '/R5F_fix/results'\n"),
("NOISE = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6'}\n",
 "NOISE = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6', 's3a_prod': 'SI1000'}\n"),
("FAM = {'dev17l': 'compact', 'dev22q': 'compact', 'dev18j': 'deep', 'dev22j': 'deep', 's3a': 's3a', 's3as': 's3a'}\n",
 "FAM = {'dev17l': 'compact', 'dev22q': 'compact', 'dev18j': 'deep', 'dev22j': 'deep', 's3a': 's3a', 's3as': 's3a', 's3a_prod': 's3a'}\n"),
("DX = {'dev17l': 'dev17lrx', 'dev22q': 'dev22qrx', 'dev18j': 'dev18jrx', 'dev22j': 'dev22jrx', 's3a': 's3a', 's3as': 's3asrx'}\n",
 "DX = {'dev17l': 'dev17lrx', 'dev22q': 'dev22qrx', 'dev18j': 'dev18jrx', 'dev22j': 'dev22jrx', 's3a': 's3arx', 's3as': 's3asrx', 's3a_prod': 's3a'}\n"),
("SET = {'dev17l': '3b_compact', 'dev22q': '3b_compact', 'dev18j': '3b_deep', 'dev22j': '3b_deep', 's3a': '3a', 's3as': '3a',\n       's2k': '2b', 's2qj': '2a'}\n",
 "SET = {'dev17l': '3b_compact', 'dev22q': '3b_compact', 'dev18j': '3b_deep', 'dev22j': '3b_deep', 's3a': '3a', 's3as': '3a',\n       's2k': '2b', 's2qj': '2a', 's3a_prod': '3a_prodcircuit'}\n"),
("         'dev22j': ('pass:P4m+D', \"grow:ZM+C'\"), 's3a': ('P5X+A3', None), 's3as': ('CAND+A3', None),\n",
 "         'dev22j': ('pass:P4m+D', \"grow:ZM+C'\"), 's3a': ('P5X+A3', 'G:ZM+P5X+A3'), 's3as': ('CAND+A3', 'G:ZM+CAND+A3'),\n         's3a_prod': ('P5X+A3', 'G:ZM+P5X+A3'),\n"),
("def set3(design, p):\n    noise = NOISE[design]; fam = FAM[design]\n",
 "def set3(design, p):\n    if FAM[design] == 's3a':          # R5F: set 3a on R5G's stack\n        return R3A.set3a(design, p)\n    noise = NOISE[design]; fam = FAM[design]\n"),
("# ------------------------------------------------------------------------------------------------------- set 2\n",
 "sys.path.insert(0, DATA + '/R5F_fix/code')\nimport r5f3a as R3A  # noqa: E402\nR3A.bind(sys.modules[__name__])\n\n\n# ------------------------------------------------------------------------------------------------------- set 2\n"),
("        for d in ('dev17l', 'dev22q', 'dev18j', 'dev22j', 's3a', 's3as'):\n",
 "        for d in ('dev17l', 'dev22q', 'dev18j', 'dev22j', 's3a', 's3as', 's3a_prod'):\n"),
]
R.append((
"""def pass_stem_of(z2g_file, design, noise, p):
    \"\"\"source pass chunk of a hand-off npz: <pass stem>.h<seed>.npz\"\"\"
    nm = re.sub(r'\\.h\\d+\\.npz$', '', os.path.basename(z2g_file))
    for d in ('%s/%s_%s_%s/ch' % (R5, design, noise, p), '%s/%s_%s_%s/reuse' % (R5, design, noise, p),
              DATA + '/R2K_set2b/ch', DATA + '/B_handoff2/heldout', DATA + '/R4S_set2a/ho'):
        if os.path.exists('%s/%s.engine.json' % (d, nm)):
            return '%s/%s' % (d, nm)
    return None
""",
"""def pass_stem_of(z2g_file, design, noise, p):
    \"\"\"source pass chunk of a hand-off npz: <pass stem>.h<seed>.npz. R5F: prefer the copy that carries the pass volume
    file (s2qj vol2.npz, s2k kvol.json). The z2g reuse jobs copy only engine, bb6 and jsonl into <point>/reuse.\"\"\"
    nm = re.sub(r'\\.h\\d+\\.npz$', '', os.path.basename(z2g_file))
    vext = '.vol2.npz' if design == 's2qj' else '.kvol.json'
    first = None
    for d in ('%s/%s_%s_%s/ch' % (R5, design, noise, p), '%s/%s_%s_%s/reuse' % (R5, design, noise, p),
              DATA + '/R2K_set2b/ch', DATA + '/B_handoff2/heldout', DATA + '/R4S_set2a/ho'):
        if os.path.exists('%s/%s.engine.json' % (d, nm)):
            if os.path.exists('%s/%s%s' % (d, nm, vext)):
                return '%s/%s' % (d, nm)
            first = first or '%s/%s' % (d, nm)
    return first
"""))
for a, b in R:
    assert s.count(a) == 1, a[:80]
    s = s.replace(a, b)
open(dst, 'w').write(s)
print(hashlib.md5(s.encode()).hexdigest())
