# compute the pass volume bookkeeping (stage_impl.vol) for A's held-out chunks into R2I_compact/boff, until a time budget
import glob, os, sys, time
sys.path.insert(0, '@QCAT_ROOT@/data/R2I_compact/code')
import stage_impl as S
t0 = time.time(); budget = float(sys.argv[1]) if len(sys.argv) > 1 else 150
done = 0
for ej in sorted(glob.glob('@QCAT_ROOT@/data/A_growth3/heldout/*.engine.json')):
    stem = os.path.basename(ej)[:-len('.engine.json')]
    out = '@QCAT_ROOT@/data/R2I_compact/boff/' + stem
    if os.path.exists(out + '.r2iV.json'):
        continue
    if time.time() - t0 > budget:
        break
    d, z = stem.split('.')[0], stem.split('.')[1]
    S.vol('@QCAT_ROOT@/data/A_growth3/heldout/' + stem, '@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir/%s_%s_0.001.pir' % (d, z), out)
    done += 1
    print(stem, '%.0fs' % (time.time() - t0), flush=True)
print('done', done)
