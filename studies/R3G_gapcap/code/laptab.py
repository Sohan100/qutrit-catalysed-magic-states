"""R3G_gapcap laptop table: builds the config from every finished wide-enumeration output (XRX: R2I's B1 rx chunks with
C and ZM; XA: A's B0 held-out chunks, ZM alone) and runs final_tab.py.  Writes @QCAT_ROOT@/studies/R3G_gapcap/tab/final_lap.txt
and .json.  Safe to run any number of times (each xf job ends with it; the last one sees every output)."""
import contextlib
import glob
import io
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
DATA = '@QCAT_ROOT@/studies' if os.path.isdir('@QCAT_ROOT@/studies') else os.path.expanduser('~/mnt/qcat/data')
R = DATA + '/R3G_gapcap'


def main():
    groups = {}
    for name, d in (('dev22q', 'dev22qrx'), ('dev17l', 'dev17lrx')):
        chs = []
        for px in sorted(glob.glob('%s/out/XRX/%s.*.pxf.npz' % (R, d))):
            b = os.path.basename(px)[:-len('.pxf.npz')]
            rx = px.replace('.pxf.npz', '.rxf.npz')
            ref = '%s/R2I_compact/rx/%s.r2iG.npz' % (DATA, b)
            cz = ref.replace('.r2iG.npz', '.r2iC.npz')
            if not (os.path.exists(rx) and os.path.exists(ref) and os.path.exists(cz)):
                continue
            import numpy as np
            nt = int(np.load(ref)['n_total'])
            chs.append({'tag': b, 'n_total': nt, 'prod': {'ref': ref, 'xf': px},
                        'rec': {'ref': ref, 'c': cz, 'xf': rx}})
        if chs:
            groups['%s B1 laptop (rx circuits, ZM + C)' % name] = chs
        chs = []
        for px in sorted(glob.glob('%s/out/XA/%s.*.pxf.npz' % (R, name))):
            b = os.path.basename(px)[:-len('.pxf.npz')]
            ref = '%s/A_growth3/out2/%s.cand.npz' % (DATA, b)
            if not os.path.exists(ref):
                continue
            import numpy as np
            nt = int(np.load(ref)['n_total'])
            chs.append({'tag': b, 'n_total': nt, 'prod': {'ref': ref, 'xf': px}, 'rec': None})
        if chs:
            groups['%s B0 laptop (production circuits, ZM alone)' % name] = chs
    os.makedirs(R + '/tab', exist_ok=True)
    cfg = {'groups': groups, 'margins': []}
    cf = R + '/tab/cfg_lap.json'
    json.dump(cfg, open(cf, 'w'), indent=1)
    import final_tab
    buf = io.StringIO()
    sys.argv = ['final_tab.py', cf, '--json', R + '/tab/final_lap.json']
    with contextlib.redirect_stdout(buf):
        final_tab.main()
    txt = 'chunks: ' + ', '.join('%s %d' % (g, len(c)) for g, c in groups.items()) + '\n' + buf.getvalue()
    open(R + '/tab/final_lap.txt', 'w').write(txt)
    print(txt)


if __name__ == '__main__':
    main()
