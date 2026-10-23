FROM python:3.10.4-slim-bullseye@sha256:b4473ae501f273874a4379f489ea0270dd4dd479d26c72d6d520fb4e717493c6 AS dependencies

ENV PYTHONDONTWRITEBYTECODE=1
COPY docker/requirements-linux-amd64.lock /install/requirements.lock
COPY dist/wheelhouse/ /install/wheels/
RUN python -m pip install --no-index --no-cache-dir --require-hashes \
    --find-links=/install/wheels --prefix=/opt/python -r /install/requirements.lock

FROM python:3.10.4-slim-bullseye@sha256:b4473ae501f273874a4379f489ea0270dd4dd479d26c72d6d520fb4e717493c6

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg \
    OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 \
    MKL_NUM_THREADS=1 \
    TZ=UTC

LABEL org.opencontainers.image.title="N=126 mass-analysis reproducibility" \
      org.opencontainers.image.description="SchottkySA 1.1.0, RionMASS 1.0.1 and the processed study inputs" \
      org.opencontainers.image.licenses="GPL-3.0-only AND CC-BY-4.0"

COPY --from=dependencies /opt/python/ /usr/local/
WORKDIR /opt/n126
COPY scripts/ scripts/
COPY settings/ settings/
COPY data/ data/
COPY figures/ figures/
COPY plotting/ plotting/
COPY docs/ docs/
COPY provenance/ provenance/
COPY docker/ docker/
COPY README.md CITATION.cff LICENSE DATA_LICENSE.md requirements.txt software_versions.json .gitignore .gitattributes .dockerignore ./
RUN chmod -R a+rX /opt/n126 && python -m pip check \
    && python scripts/verify_environment.py --exact-python && python scripts/check_archive.py

ENTRYPOINT ["python", "/opt/n126/docker/run.py"]
