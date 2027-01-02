FROM python:3.12-slim

LABEL org.opencontainers.image.source=https://github.com/break-through-cancer/nf-cell2zarr

# Nextflow shells out to `ps` for task metrics; slim images do not ship procps.
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

# The wheel is built from cell-explorer-py commit b6af7c4 (packages/cell2zarr).
# --no-deps leaves out its dashboard and scanpy, which converting does not use.
COPY requirements.txt cell2zarr-0.5.0+gb6af7c4-py3-none-any.whl /tmp/
RUN pip install --no-cache-dir -r /tmp/requirements.txt \
    && pip install --no-cache-dir --no-deps /tmp/cell2zarr-0.5.0+gb6af7c4-py3-none-any.whl \
    && rm /tmp/requirements.txt /tmp/*.whl
