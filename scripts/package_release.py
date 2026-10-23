"""Package the offline wheels and, optionally, a locally built Docker image."""

from __future__ import annotations

import argparse
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tarfile
import zipfile

from fetch_wheels import ROOT, digest

GUIDE = '''# Offline analysis dependencies

This bundle targets Linux x86_64 and Python 3.10. It contains SchottkySA 1.1.0,
RionMASS 1.0.1 and all dependency wheels. Files are checked against SHA256SUMS.
The experimental data and reproduction scripts are in the study repository.

Install without network access, from this extracted directory:

    python3.10 -m venv .venv
    .venv/bin/python -m pip install --no-index --require-hashes \\
        --find-links wheelhouse -r requirements-linux-amd64.lock

Alternatively, extract this bundle into the repository's dist/ directory and
follow docker/README.md. The Docker base image is separate; the prebuilt image
archive includes the full runtime and can be loaded without a registry.

Upstream licenses and notices remain in the wheel distributions. The original
ezodf source archive is preserved under sources/.
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--image', help='Export this local image with docker image save.')
    args = parser.parse_args()
    destination = ROOT / 'dist'
    destination.mkdir(exist_ok=True)
    source_archive = destination / 'n126-reproducibility-source.zip'
    manifest = json.loads((ROOT / 'provenance/files.json').read_text())
    with zipfile.ZipFile(source_archive, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        for name in sorted([*manifest['files'], 'provenance/files.json']):
            path = ROOT / name
            if name in manifest['files'] and digest(path) != manifest['files'][name]:
                raise ValueError(f'Changed source file: {name}; refresh the archive manifest before packaging.')
            info = zipfile.ZipInfo('n126-reproducibility/' + name)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(info, path.read_bytes())
    records = json.loads((ROOT / 'docker/wheels.json').read_text())['artifacts']
    files = {}
    for record in records:
        source = destination / 'wheelhouse' / record['filename']
        if not source.exists() or digest(source) != record['sha256']:
            raise ValueError(f"Missing or changed wheel: {record['filename']}; run scripts/fetch_wheels.py first.")
        files['wheelhouse/' + source.name] = source
    for name in ('requirements-linux-amd64.lock', 'wheels.json', 'base-image.json'):
        files[name] = ROOT / 'docker' / name
    files['software_versions.json'] = ROOT / 'software_versions.json'
    files['sources/ezodf-0.3.2.tar.gz'] = ROOT / 'docker/wheels/ezodf-0.3.2-source.tar.gz'
    content = {'README.md': GUIDE.encode()}
    checksums = {name: digest(path) for name, path in files.items()}
    checksums.update({name: hashlib.sha256(data).hexdigest() for name, data in content.items()})
    content['SHA256SUMS'] = ''.join(f'{value}  {name}\n' for name, value in sorted(checksums.items())).encode()
    bundle = destination / 'n126-offline-linux-amd64.tar.gz'
    with bundle.open('wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', filename='', mtime=0) as zipped:
        with tarfile.open(fileobj=zipped, mode='w|') as archive:
            for name in sorted(files.keys() | content.keys()):
                info = tarfile.TarInfo(name)
                info.mode = 0o644
                if name in files:
                    info.size = files[name].stat().st_size
                    with files[name].open('rb') as stream:
                        archive.addfile(info, stream)
                else:
                    info.size = len(content[name])
                    archive.addfile(info, BytesIO(content[name]))
    report = {'platform': 'linux/amd64', 'wheel_count': len(records),
              'source_archive': {'file': source_archive.name, 'sha256': digest(source_archive)},
              'offline_bundle': {'file': bundle.name, 'sha256': digest(bundle)}}
    if args.image:
        inspected = json.loads(subprocess.check_output(['docker', 'image', 'inspect', args.image], text=True))[0]
        image = destination / 'n126-reproducibility-linux-amd64.docker.tar.gz'
        temporary = image.with_suffix(image.suffix + '.part')
        with temporary.open('wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', filename='', mtime=0) as zipped:
            process = subprocess.Popen(['docker', 'image', 'save', args.image], stdout=subprocess.PIPE)
            assert process.stdout is not None
            while block := process.stdout.read(1024 * 1024):
                zipped.write(block)
            if process.wait() != 0:
                raise RuntimeError('Docker image export failed')
        temporary.replace(image)
        report['container_image'] = {'file': image.name, 'sha256': digest(image), 'image_id': inspected['Id'],
                                     'tag': args.image, 'architecture': inspected['Architecture'], 'os': inspected['Os']}
    (destination / 'release.json').write_text(json.dumps(report, indent=2) + '\n')
    release_files = [source_archive, bundle, destination / 'release.json']
    if args.image:
        release_files.append(image)
    (destination / 'SHA256SUMS').write_text(''.join(f'{digest(path)}  {path.name}\n' for path in release_files))
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
