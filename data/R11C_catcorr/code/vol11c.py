"""Pass volume of one chunk (R11C_catcorr): stage_impl.vol of the R7D stack, unchanged, writes <tag>.r2iV.json.
In correction mode no catalyst rule stops an attempt early, so a finished attempt costs V_rows_full.
    python vol11c.py <tag> <pir>"""
import os
import sys

for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/data/C_catrule/code', '@QCAT_ROOT@/data/R7D_design/code/stack7'):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
import stage_impl  # noqa: E402

r = stage_impl.vol(sys.argv[1], sys.argv[2])
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items()})
