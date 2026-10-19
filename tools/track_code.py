"""Keep git tracking exactly the code of this qcat tree.

    py -3 tools/track_code.py [--dry-run] [--commit] [-m MESSAGE]

This folder is the working tree itself (C:\\qcat is a junction to it), and .gitignore hides everything at the top level,
so outputs, venvs and job queues never show up in git. This script stages the files that tools/qcat_files.py counts as
code: new and changed ones are added, and tracked files that are gone or no longer count as code leave the index (the
files themselves stay on disk). With --commit it then commits.
"""
import argparse, os, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcat_files  # noqa: E402

REPO = qcat_files.REPO
TOOLING = ('.gitignore', '.gitattributes')


def git(*args, input=None, check=True):
    return subprocess.run(['git', '--literal-pathspecs', '-c', 'core.quotepath=off', '-C', REPO] + list(args),
                          input=input, check=check, capture_output=True, text=True).stdout


def track(dry_run=False, quiet=False):
    """Stage the code files. Returns the staged changes as git's --name-status lines."""
    code = set(qcat_files.select(REPO))
    tracked = set(git('ls-files', '-z').split('\0')) - {''}
    stale = sorted(p for p in tracked if p not in code and not p.startswith('tools/') and p not in TOOLING)
    new = sorted(code - tracked)
    changed = sorted(set(git('diff', '--name-only', '-z').split('\0')) & code)
    if not quiet:
        verb = 'would' if dry_run else 'did'
        print('%d code files; %s add %d new, stage %d changed, drop %d from git'
              % (len(code), verb, len(new), len(changed), len(stale)))
        for label, items in (('new', new), ('changed', changed), ('dropped', stale)):
            for p in items[:15]:
                print('  %s %s' % (label, p))
            if len(items) > 15:
                print('  ... and %d more %s' % (len(items) - 15, label))
    if dry_run:
        return []
    git('add', '-f', '--pathspec-from-file=-', input='\n'.join(sorted(code)) + '\n')
    git('add', '--all', 'tools', *TOOLING)
    if stale:
        git('rm', '--cached', '-q', '--pathspec-from-file=-', input='\n'.join(stale) + '\n')
    return git('diff', '--cached', '--name-status').splitlines()


def head():
    """Short commit id, with +dirty when code differs from it."""
    try:
        h = git('rev-parse', '--short', 'HEAD').strip()
    except subprocess.CalledProcessError:
        return 'no-commit'
    dirty = git('status', '--porcelain', '--untracked-files=no').strip()
    return h + ('+dirty' if dirty else '')


def commit(message=None):
    if not git('diff', '--cached', '--name-only').strip():
        print('no code changes to commit')
        return
    git('commit', '-q', '-m', message or 'Update qcat code')
    print('committed', git('rev-parse', '--short', 'HEAD').strip())


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--commit', action='store_true')
    ap.add_argument('-m', '--message')
    a = ap.parse_args()
    track(a.dry_run)
    if a.commit and not a.dry_run:
        commit(a.message)


if __name__ == '__main__':
    main()
