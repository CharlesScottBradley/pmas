# PMAS REST API

FastAPI application wrapping the five PMAS CLI tools as JSON endpoints,
plus a Jinja2-rendered landing page with a sequence-input form.

Designed for hosting at `pmas.coracleresearch.com` behind a Caddy
reverse proxy, on a $5/mo DigitalOcean droplet.

## Endpoints

| Method | Path                       | Returns       | Rate limit |
|--------|----------------------------|---------------|-----------:|
| GET    | `/`                        | HTML landing  | none       |
| GET    | `/v1/health`               | JSON          | none       |
| GET    | `/v1/version`              | JSON          | none       |
| POST   | `/v1/score`                | JSON          | 60/min/IP  |
| POST   | `/v1/mutate`               | JSON          | 60/min/IP  |
| POST   | `/v1/structural-context`   | JSON          | 60/min/IP  |
| POST   | `/v1/coaggregate`          | JSON          | 30/min/IP  |
| POST   | `/v1/visualize`            | PNG/SVG/PDF   | 20/min/IP  |
| GET    | `/docs`                    | Swagger UI    | none       |
| GET    | `/openapi.json`            | OpenAPI spec  | none       |

CORS is open to all origins (read-only public API).

## curl examples

### Score a single sequence
```bash
curl -X POST https://pmas.coracleresearch.com/v1/score \
    -H "Content-Type: application/json" \
    -d '{"sequence": "KLVFFAE"}'
```

### Mutation comparison (Aβ42 Dutch)
```bash
curl -X POST https://pmas.coracleresearch.com/v1/mutate \
    -H "Content-Type: application/json" \
    -d '{
      "sequence": "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA",
      "mutations": "E22Q"
    }'
```

### Structural sidecar (with mutation)
```bash
curl -X POST https://pmas.coracleresearch.com/v1/structural-context \
    -H "Content-Type: application/json" \
    -d '{
      "sequence": "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA",
      "mutations": "A21G",
      "hex_delta": -0.025
    }'
```

### Two-sequence co-aggregation (Aβ + α-syn)
```bash
ABETA="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
ASYN="MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"
curl -X POST https://pmas.coracleresearch.com/v1/coaggregate \
    -H "Content-Type: application/json" \
    -d "{\"seq_a\": \"$ABETA\", \"seq_b\": \"$ASYN\",
         \"label_a\": \"abeta42\", \"label_b\": \"alpha_synuclein\"}"
```

### Visualize (returns PNG bytes)
```bash
curl -X POST https://pmas.coracleresearch.com/v1/visualize \
    -H "Content-Type: application/json" \
    -d '{
      "sequence": "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA",
      "mutations": "E22Q",
      "z_impedance": true
    }' \
    --output abeta_dutch.png
```

## Local development

```bash
# From repo root.
pip install -r requirements.txt
uvicorn server.app:app --reload
# Server at http://127.0.0.1:8000
```

Run tests:
```bash
python tests/test_api.py
```

## Local Docker

```bash
# Build (from repo root).
docker build -t pmas-api:0.5 -f server/Dockerfile .

# Run.
docker run --rm -p 127.0.0.1:8000:8000 --name pmas-api pmas-api:0.5

# Health check.
curl http://127.0.0.1:8000/v1/health
```

## Production deployment ($5/mo DO droplet + Caddy)

The droplet runs Caddy on host ports 80/443 and reverse-proxies to the
PMAS container bound to `127.0.0.1:8000`. Caddy auto-fetches Let's
Encrypt TLS certs once DNS resolves.

### One-time droplet setup

(Already complete on the production droplet; documented here for
reproducibility.)

```bash
# As root on the droplet.
apt-get update -qq
apt-get install -y -qq ca-certificates curl gnupg ufw

# Docker (official repo).
install -m 0755 -d /etc/apt/keyrings
curl -fsSL https://download.docker.com/linux/ubuntu/gpg \
  -o /etc/apt/keyrings/docker.asc
chmod a+r /etc/apt/keyrings/docker.asc
echo "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.asc] \
  https://download.docker.com/linux/ubuntu \
  $(. /etc/os-release && echo $VERSION_CODENAME) stable" \
  > /etc/apt/sources.list.d/docker.list
apt-get update -qq && apt-get install -y -qq docker-ce docker-ce-cli containerd.io

# Caddy (Cloudsmith repo).
curl -1sLf 'https://dl.cloudsmith.io/public/caddy/stable/gpg.key' | \
  gpg --dearmor -o /usr/share/keyrings/caddy-stable-archive-keyring.gpg
curl -1sLf 'https://dl.cloudsmith.io/public/caddy/stable/debian.deb.txt' \
  > /etc/apt/sources.list.d/caddy-stable.list
apt-get update -qq && apt-get install -y -qq caddy

# UFW.
ufw allow 22/tcp && ufw allow 80/tcp && ufw allow 443/tcp && ufw --force enable

# Swap (helps Docker builds on small droplets).
fallocate -l 4G /swapfile && chmod 600 /swapfile
mkswap /swapfile && swapon /swapfile
echo '/swapfile none swap sw 0 0' >> /etc/fstab

# Deploy directory.
mkdir -p /opt/pmas/{src,data}
```

### Caddy config

`/etc/caddy/Caddyfile`:
```caddy
pmas.coracleresearch.com {
    reverse_proxy localhost:8000

    encode gzip

    log {
        output file /var/log/caddy/pmas.log {
            roll_size 10mb
            roll_keep 5
        }
        format json
    }

    header {
        X-Content-Type-Options nosniff
        X-Frame-Options DENY
        Referrer-Policy strict-origin-when-cross-origin
        Strict-Transport-Security "max-age=31536000; includeSubDomains"
    }
}
```

Reload after edits: `systemctl reload caddy`.

### DNS

Add an A record at the registrar (Namecheap):
```
pmas.coracleresearch.com.    A    157.230.222.144    TTL 300
```

Caddy will request a TLS cert automatically once the A record
resolves.

### Build + run on the droplet

```bash
# rsync the code to the droplet.
rsync -avz --exclude='.venv' --exclude='__pycache__' --exclude='*.pyc' \
    --exclude='.pytest_cache' --exclude='results/' --exclude='data/' \
    --exclude='methodology/' --exclude='handoff.md' \
    -e "ssh -i ~/.ssh/intelligence_basis_do" \
    /path/to/06-amyloid-predictor/ root@157.230.222.144:/opt/pmas/src/

# Build + run on the droplet.
ssh pmas
cd /opt/pmas/src
docker build -t pmas-api:0.5 -f server/Dockerfile .
docker run -d --restart=unless-stopped \
    -p 127.0.0.1:8000:8000 \
    --name pmas-api \
    pmas-api:0.5

# Verify.
curl http://127.0.0.1:8000/v1/health
docker logs pmas-api | tail
```

### Update flow

```bash
# After local code changes:
rsync -avz ... root@157.230.222.144:/opt/pmas/src/
ssh pmas 'cd /opt/pmas/src && \
    docker build -t pmas-api:0.5 -f server/Dockerfile . && \
    docker stop pmas-api && docker rm pmas-api && \
    docker run -d --restart=unless-stopped \
        -p 127.0.0.1:8000:8000 --name pmas-api pmas-api:0.5'
```

## Architecture notes

- **Stateless.** Parameters loaded once at startup via `lru_cache`.
- **Single Python process per worker.** Default 2 uvicorn workers (sufficient
  for $5 droplet; bump for higher RPS).
- **No database.** Results are computed and returned, never retained.
- **No authentication.** Public read-only API. Rate-limit by IP via slowapi.
- **CORS open `*`.** Read-only API; no credentials. Tightening allowed
  origins is an env-var change away.
- **MCP server** wrapper for LLM tool exposure is queued as a sibling
  package — not in this slot.

## Operational

- Logs: `docker logs pmas-api` (uvicorn JSON-formatted via Caddy's logging).
- Health: `GET /v1/health` (used by the container HEALTHCHECK).
- Metrics: built into DO droplet monitoring tab. Optional Plausible
  analytics on the landing page if/when configured.

## License

Engine code under Apache 2.0. Parameter table under a separate license
(see `../LICENSE-PARAMETERS.md` at the repository root). The REST API
code itself is part of the engine and follows Apache 2.0.
