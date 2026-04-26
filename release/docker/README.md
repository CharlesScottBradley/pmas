# PMAS container

Pinned, deterministic Docker image for the PMAS v0.4 amyloid scorer.
Image tag: `pmas:0.4`.

## Build

From the repository root:

```bash
docker build -t pmas:0.4 -f release/docker/Dockerfile .
```

The build copies `release/`, `tools/`, `tests/`, and `requirements.txt`
into the image. Build context is the repository root, not the
`release/docker/` subdir.

## Run

The entrypoint is a thin subcommand dispatcher:

```bash
# Help
docker run --rm pmas:0.4 help

# Single sequence (default score function = amyloid_v1, the v0.4 form)
docker run --rm pmas:0.4 score --sequence KLVFFAE

# FASTA file (mount your work directory at /work)
docker run --rm -v "$(pwd)":/work pmas:0.4 score --fasta /work/in.fasta

# Per-protein summary on a proteome FASTA
docker run --rm -v "$(pwd)":/work pmas:0.4 proteome \
    --input /work/uniprot.fasta --output /work/scores.csv

# Per-residue sliding-hex-window CSV per protein
docker run --rm -v "$(pwd)":/work pmas:0.4 per-residue \
    --input /work/canonical.fasta --output /work/per_residue/

# Wildtype vs mutant comparison (positional sequence + mutations)
docker run --rm pmas:0.4 mutate KLVFFAE F4A
docker run --rm pmas:0.4 mutate KLVFFAE F4A,V3I --json

# Per-residue PMAS profile plot (PNG; mount /work to retrieve output)
docker run --rm -v "$(pwd)":/work pmas:0.4 visualize \
    KLVFFAEDVGSNKGAII --output /work/abeta.png
docker run --rm -v "$(pwd)":/work pmas:0.4 visualize \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations E22Q --output /work/abeta_dutch.png

# Optional: structural-context overlays on the visualize output
docker run --rm -v "$(pwd)":/work pmas:0.4 visualize \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations A21G --anchor-shading --z-impedance \
    --output /work/abeta_flemish_full.png

# Structural-context (Chou-Fasman class + Z impedance + anchor cluster) sidecar
docker run --rm pmas:0.4 structural-context KLVFFAEDVGSNKGAII
docker run --rm pmas:0.4 structural-context \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA A21G --hex-delta -0.025 --json

# Two-sequence co-aggregation compatibility scorer
ABETA="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
SYNUCLEIN="MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"
docker run --rm pmas:0.4 coaggregate "$ABETA" "$SYNUCLEIN"
docker run --rm -v "$(pwd)":/work pmas:0.4 coaggregate \
    --fasta-pair /work/pair.fasta --json

# Run the unit-test suite (sanity check the image)
docker run --rm pmas:0.4 test
```

## Score functions

Three functions ship in `release/parameters.yml`:

| Name                | Form                                                                                  | Hex AUC |
|---------------------|---------------------------------------------------------------------------------------|--------:|
| `amyloid_v1`        | `mean(beta) * mean(hydro) * (1 - f_charged) * max(0, 1 - 0.30 fG_int - 1.20 fP_int)`  | 0.8521  |
| `amyloid_v1_simple` | `mean(beta) * mean(hydro)`                                                            | 0.8406  |
| `amyloid_v1_legacy` | `mean(beta) * mean(hydro) * (1 - f_charged) * (1 - f_tb_int)` (v0.3 form)             | 0.8503  |

Hex threshold for `amyloid_v1` and `amyloid_v1_legacy` (Youden-J on
WaltzDB 2.0): **1.987**. L=7 threshold for `amyloid_v1`: **1.454**.
Length-aware threshold table is built into `parameters.yml`.

Select a non-default function with `--score-fn`:

```bash
docker run --rm pmas:0.4 score --sequence VIGIAQ --score-fn amyloid_v1_legacy
docker run --rm pmas:0.4 score --sequence VIGIAQ --score-fn amyloid_v1
```

The v0.4 G/P split is what makes interior-G amyloids like VIGIAQ pass
the hex threshold under `amyloid_v1` while the v0.3 form misses them.

## Output formats

`score` (JSON):

```bash
docker run --rm pmas:0.4 score --sequence KLVFFAE --json
```

```json
{
  "sequence": "KLVFFAE",
  "length": 7,
  "score_fn": "amyloid_v1",
  "score": 1.7558,
  "components": {
    "mean_beta_propensity": 0.7714,
    "mean_hydrophobicity": 6.1314,
    "fraction_charged": 0.2857,
    "fraction_interior_G": 0.0,
    "fraction_interior_P": 0.0,
    "fraction_interior_turn_breaker": 0.0,
    "interior_length": 3
  },
  "decision": "amyloid",
  "threshold": 1.454
}
```

`proteome` outputs a CSV with columns documented in
`release/human_proteome_scores.provenance.json`.

`per-residue` outputs one CSV per FASTA record, with columns
documented in `release/canonical_amyloids/ANNOTATIONS.md`.

## Reproducibility

The image is hermetic. With pinned PyYAML, numpy, scikit-learn and a
fixed `parameters.yml`, every run on the same input produces a
byte-identical CSV. `release/human_proteome_scores.provenance.json`
records the SHA-256 of the source FASTA used to produce
`release/human_proteome_scores.csv`.

## Calibration summary at image build

| Metric                       | Value   |
|------------------------------|---------|
| WaltzDB 2.0 hex AUC          | 0.8521  |
| WaltzDB 2.0 hex MCC          | 0.5651  |
| WaltzDB 2.0 hex F1           | 0.7357  |
| 5-fold CV mean AUC           | 0.8515  |
| 5-fold CV std AUC            | 0.0123  |
| iAmyP test split AUC         | 0.8574  |
| iAmyP test split MCC         | 0.591   |
| CPAD 2.0 L=7-10 pool AUC     | 0.8144  |
| CPAD pool delta vs v0.3      | +0.0210 |
| CPAD pool delta CI 95        | [+0.0060, +0.0357] |

## CI integration

Minimal pipeline step:

```yaml
- name: PMAS smoke test
  run: |
    docker build -t pmas:0.4 -f release/docker/Dockerfile .
    docker run --rm pmas:0.4 test
    docker run --rm pmas:0.4 score --sequence KLVFFAE | grep -q amyloid
```

## License and citation

See `release/README.md` for license terms and the citation block.
The bioRxiv preprint is pending.
