"""Check the complete container dependency set against the wheel manifest."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path
import platform

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exact-python', action='store_true')
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    expected = json.loads((ROOT / 'docker/wheels.json').read_text())['artifacts']
    packages = {}
    for record in expected:
        actual = version(record['name'])
        if actual != record['version']:
            raise ValueError(f"{record['name']}: expected {record['version']}, found {actual}")
        packages[record['name']] = actual
    if args.exact_python:
        required = json.loads((ROOT / 'docker/base-image.json').read_text())['python_version']
        if platform.python_version() != required:
            raise ValueError(f'Expected Python {required}; found {platform.python_version()}')
    result = {'passed': True, 'python': platform.python_version(), 'platform': platform.system(),
              'architecture': platform.machine(), 'packages': packages}
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(result, indent=2) + '\n')
    print(f"Verified {len(packages)} packages; Python {result['python']}, {result['architecture']}.")


if __name__ == '__main__':
    main()
