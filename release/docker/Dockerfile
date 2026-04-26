# PMAS — Polar-Multipole Amyloid Scoring
# Container image: pmas:0.4
#
# Pinned, deterministic build of the v0.4 PMAS engine. The image includes:
#   - tools/score_engine.py (single-sequence and FASTA scoring)
#   - tools/proteome_scorer.py (proteome / per-residue mode)
#   - release/parameters.yml (v0.4 calibrated parameter table)
#   - release/canonical_amyloids/ (curated canonical-amyloid set + per-residue CSVs)
#   - release/human_proteome_scores.csv (precomputed UniProt human reviewed scores)
#   - tests/ (unit + smoke tests for image-level CI)
#
# Entrypoint dispatches on the first argument:
#   docker run --rm pmas:0.4 score    --sequence KLVFFAE
#   docker run --rm pmas:0.4 proteome --input /work/in.fasta --output /work/out.csv
#   docker run --rm pmas:0.4 per-residue --input /work/in.fasta --output /work/out_dir/
#   docker run --rm pmas:0.4 test
#
# Build:
#   docker build -t pmas:0.4 -f release/docker/Dockerfile .
#
# Image expects to be built from the repository root (so the COPY paths below resolve).

FROM python:3.12-slim AS base

LABEL org.opencontainers.image.title="PMAS"
LABEL org.opencontainers.image.description="Polar-Multipole Amyloid Scoring engine and parameter table v0.4"
LABEL org.opencontainers.image.version="0.4"
LABEL org.opencontainers.image.licenses="See release/README.md and accompanying license terms"
LABEL org.opencontainers.image.source="bioRxiv preprint pending"

# Run as non-root for safety.
RUN groupadd --system --gid 1000 pmas \
 && useradd  --system --uid 1000 --gid pmas --create-home --shell /bin/bash pmas

WORKDIR /opt/pmas

# Install pinned runtime dependencies before copying source so the layer
# caches across source edits.
COPY requirements.txt ./requirements.txt
RUN pip install --no-cache-dir --upgrade pip \
 && pip install --no-cache-dir -r requirements.txt

# Copy the public-facing release artifacts and the engine.
COPY release/ ./release/
COPY tools/ ./tools/
COPY tests/ ./tests/

# Install a thin dispatch wrapper at /usr/local/bin/pmas.
COPY release/docker/entrypoint.sh /usr/local/bin/pmas
RUN chmod +x /usr/local/bin/pmas

# Health check: smoke-test the engine on a known reference hex.
HEALTHCHECK --interval=30s --timeout=15s --retries=3 --start-period=5s \
    CMD python tools/score_engine.py --sequence KLVFFAE >/dev/null 2>&1 || exit 1

USER pmas:pmas

ENV PYTHONUNBUFFERED=1
ENV PYTHONPATH=/opt/pmas

ENTRYPOINT ["/usr/local/bin/pmas"]
CMD ["help"]
