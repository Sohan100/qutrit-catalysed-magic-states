"""Which files of the qcat tree count as code: the set that track_code.py keeps in git and that qcat_cluster.py push
uploads to the cluster. Outputs (tables, samples, .npz/.npy, job queues, venvs) stay out.

The rules follow what the orchestrator put in the first cluster bundle, extended to every study:
- top-level worker.py, install.py, README.md, requirements.txt;
- root/home/claude/work: the simulator package, everything except large binary data;
- root/tmp/claude-0/scratch: the production drivers (source files, plus small .pir/.json next to them);
- data/<study>/<any folder with "code" in its name> and data/<study>/pir: everything;
- data/<study>/cult/cult: the exact-T cultivation sampler package;
- source and doc files anywhere else under data/ (reports, ORCH notes, cluster scripts, one-off drivers).
"""
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__))).replace('\\', '/')
LIVE = os.environ.get('QCAT_LIVE', REPO)   # this folder is the live tree; @QCAT_ROOT@ is a junction to it

TOP_FILES = ('worker.py', 'install.py', 'README.md', 'requirements.txt')
SKIP_DIRS = {'__pycache__', '.git', 'venv', 'venv313', 'jobs', '.pytest_cache', '.mypy_cache', 'node_modules'}
SOURCE_EXT = {'.py', '.sh', '.cpp', '.cc', '.c', '.h', '.hpp', '.md', '.toml', '.cfg', '.ini', '.patch', '.bat',
              '.ps1', '.mu', '.stim', '.b64'}
BINARY_DATA_EXT = {'.npz', '.npy', '.pkl', '.gz', '.tgz', '.tar', '.zip', '.exe', '.pyc', '.00', '.01'}
SMALL_INPUT_EXT = {'.pir', '.json'}

MAX_CODE_FILE = 10_000_000   # bytes; anything bigger is data, whatever its folder
MAX_SIMULATOR_FILE = 20_000_000   # the simulator's lookup tables (gadgets/luts) run to 14 MB
MAX_SOURCE_FILE = 2_000_000
MAX_SMALL_INPUT = 2_000_000
MAX_CODE_ARCHIVE = 1_000_000   # code snapshots (.tgz) that studies keep next to their code


def _ext(name):
    return os.path.splitext(name)[1].lower()


def _wanted(rel, name, size):
    """rel is the path relative to the live root, with forward slashes."""
    if name.startswith('.fuse_hidden') or name.endswith('~'):
        return False
    ext = _ext(name)
    parts = rel.split('/')
    if ext in SOURCE_EXT and size <= MAX_SOURCE_FILE:
        return True
    if rel.startswith('root/home/claude/work/'):
        return size <= MAX_SIMULATOR_FILE and ext not in BINARY_DATA_EXT
    if rel.startswith('root/tmp/claude-0/scratch/'):
        return ext in SMALL_INPUT_EXT and size <= MAX_SMALL_INPUT and 'tables' not in parts
    if parts[0] == 'data' and len(parts) >= 4:
        folder = parts[2]
        if 'code' in folder or folder == 'pir' or parts[2:4] == ['cult', 'cult']:
            if ext in BINARY_DATA_EXT:
                return ext in ('.tgz', '.gz', '.tar') and size <= MAX_CODE_ARCHIVE
            return size <= MAX_CODE_FILE
    return False


def select(live=LIVE):
    """Return {relpath: abspath} for the code files of the live tree."""
    live = live.replace('\\', '/').rstrip('/')
    out = {}
    for name in TOP_FILES:
        p = live + '/' + name
        if os.path.isfile(p):
            out[name] = p
    for top in ('root', 'data'):
        for dp, dn, fn in os.walk(live + '/' + top):
            dn[:] = [d for d in dn if d not in SKIP_DIRS]
            rel_dir = os.path.relpath(dp, live).replace('\\', '/')
            for name in fn:
                p = dp.replace('\\', '/') + '/' + name
                try:
                    size = os.path.getsize(p)
                except OSError:
                    continue
                rel = rel_dir + '/' + name
                if _wanted(rel, name, size):
                    out[rel] = p
    return out
