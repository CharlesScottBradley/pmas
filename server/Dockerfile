# PMAS REST API server image.
# Image: pmas-api:0.5
#
# Wraps the five PMAS CLI tools as JSON endpoints + a Jinja2-rendered
# landing page. Deploy behind Caddy (Caddy on host port 80/443 reverse
# proxies to this container on 127.0.0.1:8000).
#
# Build (from repo root):
#   docker build -t pmas-api:0.5 -f server/Dockerfile .
#
# Run:
#   docker run --rm -p 127.0.0.1:8000:8000 --name pmas-api pmas-api:0.5
#
# Health: GET http://127.0.0.1:8000/v1/health

FROM python:3.12-slim AS base

LABEL org.opencontainers.image.title="PMAS API"
LABEL org.opencontainers.image.description="REST API wrapping the PMAS amyloid predictor"
LABEL org.opencontainers.image.version="0.5"
LABEL org.opencontainers.image.licenses="Apache-2.0 (engine), see LICENSE-PARAMETERS.md for the parameter table"

# Non-root user.
RUN groupadd --system --gid 1000 pmas \
 && useradd  --system --uid 1000 --gid pmas --create-home --shell /bin/bash pmas

WORKDIR /opt/pmas

# Install pinned runtime deps. Cache layer.
COPY requirements.txt ./
RUN pip install --no-cache-dir --upgrade pip \
 && pip install --no-cache-dir -r requirements.txt

# Copy the engine + parameter table + server code. The release/
# directory is intentionally pruned to just parameters.yml and
# calibration_notes.md to keep the image small (the rest of release/
# is for the open-source CLI bundle, not the API).
COPY tools/ ./tools/
COPY server/ ./server/
COPY release/parameters.yml ./release/parameters.yml
COPY release/calibration_notes.md ./release/calibration_notes.md

# Health check: the /v1/health endpoint.
HEALTHCHECK --interval=30s --timeout=10s --retries=3 --start-period=10s \
    CMD python -c "import urllib.request, sys; \
        sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:8000/v1/health', timeout=5).status == 200 else 1)" \
    || exit 1

USER pmas:pmas

ENV PYTHONUNBUFFERED=1
ENV PYTHONPATH=/opt/pmas

EXPOSE 8000

# Two workers default — enough for a $5/mo droplet, can scale later.
CMD ["uvicorn", "server.app:app", \
     "--host", "0.0.0.0", "--port", "8000", \
     "--workers", "2", "--proxy-headers", \
     "--forwarded-allow-ips", "127.0.0.1", \
     "--log-level", "info"]
