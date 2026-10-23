"""Reproduce masses, mass filters and figures; optionally refit the spectra first."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def run(script, *arguments):
    subprocess.run([sys.executable, str(ROOT / script), *map(str, arguments)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='Repeat all 18 spectral fits and bootstrap calculations.')
    parser.add_argument('--verify-only', action='store_true', help='Check archived hashes and numerical source data.')
    parser.add_argument('--output', type=Path, default=ROOT / 'build')
    parser.add_argument('--workers', type=int, default=3)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    output = args.output.resolve()
    os.environ.setdefault('MPLBACKEND', 'Agg')
    if args.verify_only:
        run('scripts/check_archive.py')
        run('scripts/verify_results.py')
        return
    if (output / 'masses').exists():
        parser.error('Choose a new --output directory; existing calibration results are preserved.')
    output.mkdir(parents=True, exist_ok=True)
    mass_arguments = ['--output', output / 'masses']
    if args.full:
        for setting in ('203Pt', '204AuPt', '205Au77', '206Au'):
            run('scripts/replay_spectra.py', '--setting', setting, '--workers', args.workers,
                '--output', output / 'spectra' / setting)
        mass_arguments += ['--frequency-root', output / 'spectra']
    run('scripts/replay_masses.py', *mass_arguments)
    run('plotting/scripts/prepare_inputs.py', '--mass-root', output / 'masses')
    run('plotting/build_figures.py', '--workers', args.workers)
    run('plotting/scripts/verify_figures.py', '--settings-root', ROOT / 'settings')
    run('scripts/collect_results.py', '--mass-root', output / 'masses', '--output', output / 'data')
    run('scripts/verify_results.py', '--data', output / 'data', '--report', output / 'verification.json')
    shutil.copytree(ROOT / 'plotting/build/figures', output / 'figures', dirs_exist_ok=True)
    print(f'Reproduced results and figures: {output}')


if __name__ == '__main__':
    main()
