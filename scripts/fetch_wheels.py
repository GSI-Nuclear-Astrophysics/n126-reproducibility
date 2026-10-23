"""Collect the locked Linux/Python 3.10 wheels and verify their SHA-256 hashes."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest() if hasattr(hashlib, 'file_digest') else hashlib.sha256(stream.read()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT / 'dist/wheelhouse')
    parser.add_argument('--offline', action='store_true', help='Use existing files and vendored wheels only.')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    records = json.loads((ROOT / 'docker/wheels.json').read_text())['artifacts']
    for record in records:
        name = record['filename']
        if Path(name).name != name:
            raise ValueError(f'Invalid wheel filename: {name}')
        target = args.output / name
        if not target.exists():
            temporary = target.with_suffix(target.suffix + '.part')
            if 'vendored_path' in record:
                shutil.copyfile(ROOT / record['vendored_path'], temporary)
            elif args.offline:
                raise FileNotFoundError(f'Missing offline dependency: {name}')
            else:
                print(f'Downloading {name}', flush=True)
                with urlopen(record['url'], timeout=120) as source, temporary.open('wb') as destination:
                    shutil.copyfileobj(source, destination)
            if digest(temporary) != record['sha256']:
                raise ValueError(f'Checksum differs: {name}')
            temporary.replace(target)
        if digest(target) != record['sha256']:
            raise ValueError(f'Checksum differs: {name}')
    print(f'Verified {len(records)} wheels in {args.output}')


if __name__ == '__main__':
    main()
