# One image per tool, built from that tool's conda env file, so -profile docker,
# -profile singularity and -profile conda run the same pinned versions.
#
# Build all (both platforms where the tool exists): containers/build_images.sh
# Build one by hand:
#   docker buildx build --platform linux/arm64,linux/amd64 --build-arg ENV=bedtools \
#     -f containers/Dockerfile.tool -t ghcr.io/cyril-kuma/ampliresist-bedtools:2.31.1 .
FROM mambaorg/micromamba:2.10.0@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

ARG ENV
LABEL org.opencontainers.image.source="https://github.com/cyril-kuma/ampliresist" \
      org.opencontainers.image.description="ampliresist: ${ENV} environment (envs/${ENV}.yml)"

# Nextflow reads task metrics with ps; the base image has none.
USER root
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

COPY --chown=$MAMBA_USER:$MAMBA_USER envs/${ENV}.yml /tmp/env.yml
RUN micromamba install -y -n base -f /tmp/env.yml && micromamba clean --all --yes

# Tools on PATH for any user id (Nextflow runs containers as the host user,
# which bypasses the micromamba entrypoint's activation).
ENV PATH=/opt/conda/bin:$PATH
