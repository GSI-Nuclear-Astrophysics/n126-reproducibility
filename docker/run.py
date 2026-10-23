"""Run in a temporary working copy so the archived inputs remain unchanged."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    arguments = sys.argv[1:]
    if not any(value == '--output' or value.startswith('--output=') for value in arguments):
        arguments += ['--output', '/results']
    with tempfile.TemporaryDirectory(prefix='n126-') as temporary:
        work = Path(temporary) / 'analysis'
        shutil.copytree('/opt/n126', work)
        subprocess.run([sys.executable, str(work / 'scripts/verify_environment.py'), '--exact-python'], check=True)
        return subprocess.run([sys.executable, str(work / 'scripts/reproduce.py'), *arguments], cwd=work).returncode


if __name__ == '__main__':
    raise SystemExit(main())
