"""Verify every distributed file against the recorded SHA-256 manifest."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    manifest = json.loads((ROOT / 'provenance/files.json').read_text())
    for name, expected in manifest['files'].items():
        path = ROOT / name
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f'Checksum differs: {name}')
    print(f"Verified {len(manifest['files'])} distributed files.")


if __name__ == '__main__':
    main()
