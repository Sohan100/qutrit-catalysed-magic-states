# volume bookkeeping for C's round-1 laptop held-out chunks (production circuits) into R2I_compact/boffc
import glob, os, sys, time
sys.path.insert(0, '@QCAT_ROOT@/data/R2I_compact/code')
import stage_impl as S
t0 = time.time(); budget = float(sys.argv[1]) if len(sys.argv) > 1 else 150
os.makedirs('@QCAT_ROOT@/data/R2I_compact/boffc', exist_ok=True)
for ej in sorted(glob.glob('@QCAT_ROOT@/data/C_catrule/heldout/dev*.engine.json')):
    stem = os.path.basename(ej)[:-len('.engine.json')]
    tag = '@QCAT_ROOT@/data/C_catrule/heldout/' + stem
    out = '@QCAT_ROOT@/data/R2I_compact/boffc/' + stem
    if os.path.exists(out + '.r2iV.json') or not os.path.exists(tag + '.cand.npz') or not os.path.exists(tag + '.jsonl.gz'):
        continue
    if time.time() - t0 > budget:
        break
    d, z = stem.split('.')[0], stem.split('.')[1]
    S.vol(tag, '@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir/%s_%s_0.001.pir' % (d, z), out)
    print(stem, '%.0fs' % (time.time() - t0), flush=True)
