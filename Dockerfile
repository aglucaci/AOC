# AOC runtime image: the locked linux-64 environment (envs/AOC.conda-lock.yml)
# plus the aoc package. Used by Snakemake's `container` directive
# (--software-deployment-method apptainer) or directly with docker run.
#
# Release images are published by .github/workflows/container.yml. Refer to
# them by digest (ghcr.io/OWNER/aoc@sha256:...), never by tag alone.
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

COPY --chown=$MAMBA_USER:$MAMBA_USER envs/AOC.conda-lock.yml /tmp/AOC.conda-lock.yml
RUN micromamba install -y -n base -f /tmp/AOC.conda-lock.yml \
 && micromamba clean --all --yes \
 && rm /tmp/AOC.conda-lock.yml

# Apptainer does not run the image entrypoint, so put the environment on PATH.
ENV PATH=/opt/conda/bin:$PATH

COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/aoc
RUN pip install --no-deps --no-cache-dir -e /opt/aoc && aoc version
WORKDIR /opt/aoc

LABEL org.opencontainers.image.source="https://github.com/aglucaci/AOC" \
      org.opencontainers.image.description="AOC: reproducible natural-selection analysis (Snakemake + HyPhy)" \
      org.opencontainers.image.licenses="GPL-3.0-only"
