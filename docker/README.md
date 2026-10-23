# Container and offline installation

The container uses Python 3.10.4, SchottkySA 1.1.0 and RionMASS 1.0.1. All 30 dependency wheels are locked by version and SHA-256. The base image is pinned to its Linux/amd64 manifest digest in `base-image.json`.

The published application wheels and a locally built ezodf wheel are kept in `docker/wheels/`. The complete wheelhouse and image archives belong in `dist/`, which is excluded from Git. The wheel manifest records the source of each artifact.

## Build

From the repository root:

```sh
python scripts/fetch_wheels.py
docker build --platform linux/amd64 -f docker/Dockerfile -t n126-reproducibility:2026-10-23 .
```

The first command downloads only the checksum-matched files recorded in `wheels.json`. The image build installs from those wheels without contacting PyPI. Docker still needs the pinned base image locally, or permission to pull it.

## Run

```sh
mkdir -p build/container
docker run --rm --network none \
  --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=$(pwd)/build/container,dst=/results" \
  n126-reproducibility:2026-10-23
```

This runs the mass calibrations, figure calculations and numerical checks. Add `--full --workers 3` after the image name to repeat all 18 spectral fits and their bootstrap calculations. Choose a fresh output directory for another run. The container checks its package versions and runs in a temporary copy, preserving the archived inputs.

A quick archive check needs no output mount:

```sh
docker run --rm --network none n126-reproducibility:2026-10-23 --verify-only
```

The container runs the command-line analysis. GUI dependencies are not included.

## Use the release archives

Load the image without downloading packages or a base image:

```sh
docker image load -i n126-reproducibility-linux-amd64.docker.tar.gz
```

Then use the run commands above. Verify the supplied release checksums before loading.

The separate `n126-offline-linux-amd64.tar.gz` bundle contains all wheels, the dependency lock and an installation guide. Extract it to `dist/` so the repository has `dist/wheelhouse/*.whl`, then run:

```sh
python scripts/fetch_wheels.py --offline
```

It can also install the analysis dependencies into a Python 3.10 virtual environment without Docker. Its compiled wheels target Linux x86_64. The ordinary `requirements.txt` remains the installation route for other supported Python platforms.

## Validation

`validation.json` records a successful native Docker run with networking disabled and a non-root user: all 18 spectral fits, 24 frequency observables, five calibration configurations and 81 derived observables were checked. The scientific-source fingerprint matches the repository.

To create the offline wheel archive and export a locally built image:

```sh
python scripts/package_release.py --image n126-reproducibility:2026-10-23
```

This writes the study source ZIP, offline wheel bundle, Docker image archive, `release.json` and `SHA256SUMS` to `dist/`.
