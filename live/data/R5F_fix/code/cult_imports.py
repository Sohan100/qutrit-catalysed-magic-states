"""R5F: report which modules the cultivation port can import on this interpreter (never fails the job).
   python cult_imports.py"""
import importlib, os, pkgutil, sys, traceback
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.dirname(os.path.dirname(HERE))
print('python', sys.version.split()[0], sys.executable)
for m in ['numpy', 'scipy', 'stim', 'sinter', 'pymatching', 'numba', 'networkx', 'matplotlib', 'pytest',
          'chromobius', 'pygltflib']:
    try:
        mod = importlib.import_module(m)
        print('OK', m, getattr(mod, '__version__', ''))
    except Exception as e:
        print('MISSING', m, repr(e))
src = os.path.join(DATA, 'R5C_campaign', 'cult', 'cult', 'src')
gsj = os.path.join(DATA, 'R5C_campaign', 'cult', 'gsj', 'src')
sys.path.insert(0, src)
sys.path.insert(0, gsj)
bad = 0
for m in ['circuits', 'pipeline', 'decoder', 'exactsim', 'frames', 'program', 'dense', 'cultiv', 'gen']:
    try:
        importlib.import_module(m)
        print('OK', m)
    except Exception:
        bad += 1
        print('FAIL', m)
        traceback.print_exc(file=sys.stdout)
for pkg in ['cultiv', 'gen']:
    p = importlib.import_module(pkg)
    for info in pkgutil.walk_packages(p.__path__, pkg + '.'):
        if info.name.endswith('_test'):
            continue
        try:
            importlib.import_module(info.name)
        except Exception as e:
            bad += 1
            print('FAIL', info.name, repr(e))
print('import failures', bad)
