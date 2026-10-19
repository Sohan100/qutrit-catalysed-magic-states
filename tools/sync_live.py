"""Mirror the code of the live qcat tree (C:/qcat) into live/ of this repo.

    py -3 tools/sync_live.py [--dry-run] [--commit] [--live C:/qcat]

Copies new and changed code files (see qcat_files.py for what counts as code) and removes files from live/ that are no
longer code in C:/qcat; git history keeps the old versions. With --commit it then commits live/ if anything changed.
C:/qcat stays the working copy: the laptop worker, the orchestrator's mount and every C:/qcat path point at it.
"""
import argparse, filecmp, os, shutil, subprocess, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcat_files  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__))).replace('\\', '/')
MIRROR = REPO + '/live'


def mirror_files():
    out = set()
    for dp, dn, fn in os.walk(MIRROR):
        for name in fn:
            out.add(os.path.relpath(os.path.join(dp, name), MIRROR).replace('\\', '/'))
    return out


def sync(live, dry_run=False, quiet=False):
    """Bring live/ in line with the code of LIVE. Returns (added, changed, removed) relpath lists."""
    src = qcat_files.select(live)
    have = mirror_files()
    added, changed = [], []
    for rel, path in sorted(src.items()):
        dst = MIRROR + '/' + rel
        if rel not in have:
            added.append(rel)
        elif not filecmp.cmp(path, dst, shallow=False):
            changed.append(rel)
        else:
            continue
        if not dry_run:
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copyfile(path, dst)
    removed = sorted(have - set(src))
    if not dry_run:
        for rel in removed:
            os.remove(MIRROR + '/' + rel)
        for dp, dn, fn in os.walk(MIRROR, topdown=False):
            if dp != MIRROR and not os.listdir(dp):
                os.rmdir(dp)
    if not quiet:
        size = sum(os.path.getsize(p) for p in src.values())
        verb = 'would' if dry_run else 'did'
        print('%d code files in %s (%.1f MB); %s add %d, update %d, remove %d'
              % (len(src), live, size / 1e6, verb, len(added), len(changed), len(removed)))
        for label, items in (('added', added), ('updated', changed), ('removed', removed)):
            for rel in items[:15]:
                print('  %s %s' % (label, rel))
            if len(items) > 15:
                print('  ... and %d more %s' % (len(items) - 15, label))
    return added, changed, removed


def git(*args, check=True):
    return subprocess.run(['git', '-C', REPO] + list(args), check=check, capture_output=True, text=True).stdout.strip()


def commit(message=None):
    git('add', '-A', 'live')
    if not git('status', '--porcelain', 'live'):
        print('live/ unchanged, nothing to commit')
        return
    git('commit', '-q', '-m', message or 'Sync live/ from C:/qcat (%s)' % time.strftime('%Y-%m-%d %H:%M'))
    print('committed', git('rev-parse', '--short', 'HEAD'))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--live', default=qcat_files.LIVE)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--commit', action='store_true')
    a = ap.parse_args()
    sync(a.live, a.dry_run)
    if a.commit and not a.dry_run:
        commit()


if __name__ == '__main__':
    main()
