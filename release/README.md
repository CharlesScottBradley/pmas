# PMAS — Release artifacts

This directory contains the public-facing PMAS package. Everything
here is shippable as is; nothing in `methodology/` is referenced.

## Contents

- `parameters.yml` — calibrated parameter table for the twenty
  standard amino acids, plus three score functions (`amyloid_v1`
  v0.5 form with re-fit residue values + G/P-split interior
  penalty, `amyloid_v1_simple` two-term baseline, `amyloid_v1_legacy`
  v0.3 uniform-penalty form preserved for backward comparability).
  Reserved placeholders for sibling scorers M4 (folding rate),
  M7 (binding emission), M9 (kinetics). The IP.
- `calibration_notes.md` — full v0.5 calibration evidence, drop-one
  ablation, 5-fold CV, per-length AUC deltas, applicability domain.
- `human_proteome_scores.csv` — pre-computed amyloid scores for the
  full UniProt human reviewed proteome (UP000005640, 20,416 SwissProt
  canonical sequences). Per-protein full-sequence score plus
  sliding-hex-window summary (max, mean, count above threshold).
- `human_proteome_scores.provenance.json` — source FASTA SHA-256,
  query, fetch date, score-distribution summary.
- `canonical_amyloids/` — ten curated canonical-amyloid sequences
  (Abeta42, IAPP, alpha-synuclein, tau 2N4R, TTR mature, PrP 23-230,
  beta-2-microglobulin mature, huntingtin exon-1 Q21 canonical, Sup35 NM,
  lysozyme D67H mutant). One per-residue CSV per protein, plus
  `ANNOTATIONS.md` comparing PMAS top hits to literature aggregation
  cores. The curated FASTA is `canonical_amyloids.fasta`.
- `canonical_amyloids/figures/` — reference PMAS profile plots: one
  per canonical sequence (10), six disease-mutation overlays
  (Aβ42 E22Q Dutch, E22G Iowa, E22K Italian, A21G Flemish, α-syn A53T,
  IAPP S20G), three structural-context showcase plots
  (`*_full.png` — WT/MT overlay with anchor-cluster shading and Z-impedance
  panel for Flemish, A53T, and S20G), and one component-breakdown panel.
  Per-figure description in `canonical_amyloids/figures/README.md`.
  Sequences ≤80 aa carry per-position residue letters colored by the
  Chou-Fasman / Cβ-branching class assignment described in
  `tools/structural_context.py`.
- `docker/` — Dockerfile, entrypoint, manifest, and `.dockerignore`
  for the `pmas:0.4` CLI container. See `docker/README.md` for build
  and run instructions.
- `../server/` — REST API server (FastAPI + Jinja landing page +
  separate `pmas-api:0.5` Docker image). Endpoints: POST `/v1/score`,
  `/v1/mutate`, `/v1/structural-context`, `/v1/coaggregate`,
  `/v1/visualize`, plus GET `/v1/health` and an interactive `/docs`
  (Swagger UI). See `../server/README.md` for endpoint details, curl
  examples, and the droplet deployment recipe.
- `examples/` — ten worked walkthroughs that exercise the five
  CLI tools end-to-end on canonical aggregation cases:
  eight single-sequence cases (Aβ42 Iowa / Dutch / Italian / Flemish,
  α-synuclein A53T, IAPP S20G, tau P301L, huntingtin polyQ ladder
  Q21 / Q36 / Q42) plus two co-aggregation pairs (Aβ + α-synuclein
  positive cross-seeder, Aβ + lysozyme applicability boundary).
  Each markdown contains biological context, the exact CLI commands
  used, verbatim output snippets, and a literature interpretation.
  See `examples/README.md` for the index and a full verdict table.

## Reproduction

```bash
pip install -r ../requirements.txt
python ../tools/score_engine.py --sequence KLVFFAE
python ../tools/score_engine.py --sequence VIGIAQ --score-fn amyloid_v1
python ../tools/proteome_scorer.py --mode proteome \
    --input ../data/proteomes/human_uniprot_reviewed.fasta \
    --output human_proteome_scores.csv
python ../tools/proteome_scorer.py --mode per-residue \
    --input canonical_amyloids/canonical_amyloids.fasta \
    --output canonical_amyloids/
python ../tools/mutation_scorer.py KLVFFAE F4A
python ../tools/mutation_scorer.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA E22Q --json
python ../tools/visualize.py KLVFFAEDVGSNKGAII --output abeta_core.png
python ../tools/visualize.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations E22Q --output abeta_dutch.png
python ../tools/visualize.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations A21G --anchor-shading --z-impedance \
    --output abeta_flemish_full.png
python ../tools/visualize.py --fasta canonical_amyloids/canonical_amyloids.fasta \
    --output-dir canonical_amyloids/figures/
python ../tools/structural_context.py KLVFFAEDVGSNKGAII
python ../tools/structural_context.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA A21G --hex-delta -0.025 --json
python ../tools/coaggregation_scorer.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTK \
    --label-a abeta42 --label-b alpha_synuclein
```

The `examples/` directory pairs the four CLI entry points into worked
walkthroughs. Reproduce a single case end-to-end:

```bash
SEQ="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
python ../tools/score_engine.py --sequence "$SEQ"
python ../tools/mutation_scorer.py "$SEQ" E22Q
python ../tools/structural_context.py "$SEQ" E22Q --hex-delta 0.041
python ../tools/visualize.py "$SEQ" --mutations E22Q \
    --output examples_E22Q.png

# Or the polyQ-ladder boundary demo:
python ../tools/score_engine.py --sequence QQQQQQ
```

The `mutation_scorer.py` tool reuses the same parameter table and score
function. It reports the wildtype-vs-mutant delta on the full sequence
plus per-hex-window deltas, with rescued (WT amyloid -> MT not_amyloid)
and created (WT not_amyloid -> MT amyloid) callouts. Multi-mutation
support: `python ../tools/mutation_scorer.py SEQ F4A,V3I`.

The `visualize.py` tool renders per-residue PMAS profile plots. Modes:
single sequence (one curve, hex windows above threshold shaded), WT/MT
overlay with delta strip below (`--mutations`), five-panel component
breakdown (`--components`), batch over a FASTA (`--fasta` /
`--output-dir`), or read-from-CSV (`--csv` consumes the per-residue
output of `proteome_scorer.py`). Three structural-context overlays are
optional: `--anchor-shading` shades beta-anchor cluster regions on the
score panel, `--z-impedance` adds a per-residue mechanical-impedance
panel beneath the score curve, and class-colored x-tick residue letters
are on by default (use `--no-classes` to disable). Sequence-length
limits and class-coloring rules are documented in
`tools/structural_context.py`.

The `structural_context.py` tool exposes the Chou-Fasman / Hovmöller
sidecar directly. It reports per-residue class composition, per-residue
mechanical impedance Z, beta-anchor cluster spans, and (when given a
mutation spec) the class flip, Z-break gain or loss, anchor-cluster
gain or loss, and a narrative tag classifying the mutation as
hex-propensity dominant, mixed mechanisms, structural softening, or
structural-mechanism dominant. The narrative tag pulls in the PMAS hex
delta via the optional `--hex-delta` argument.

The `coaggregation_scorer.py` tool extends PMAS to two-sequence
analysis. Given two protein sequences, it enumerates every hex window
above the amyloid threshold in each, then scores cross-pair
compatibility from a weighted combination of Chou-Fasman class match,
4-feature chemistry similarity, and residue identity. Reports max
similarity, mean top-10 similarity, count of compatible pairs,
asymmetric A→B and B→A nucleation scores, and a narrative tag
(cross_seeding_compatible / mixed_compatibility / low_compatibility /
homotypic_dominant_a / homotypic_dominant_b / single_template_a /
single_template_b / unlikely_pair). Solvent accessibility and
native-fold protection are not modelled; the score reports
chemistry-and-class compatibility *given* both regions are accessible.

Or use the CLI container:

```bash
docker build -t pmas:0.4 -f docker/Dockerfile ..
docker run --rm pmas:0.4 score --sequence KLVFFAE
```

Or use the REST API (separate container; see `../server/README.md`):

```bash
docker build -t pmas-api:0.5 -f ../server/Dockerfile ..
docker run --rm -p 127.0.0.1:8000:8000 pmas-api:0.5

# In another shell:
curl -X POST http://127.0.0.1:8000/v1/score \
    -H "Content-Type: application/json" \
    -d '{"sequence": "KLVFFAE"}'
```

## What licenses

The parameter values per residue are the licensable asset. The score
functions in `parameters.yml`, the engine in `tools/score_engine.py`,
and the proteome scorer in `tools/proteome_scorer.py` are open and
reproducible under the publication license.

The pre-computed proteome scores and per-residue canonical amyloid
CSVs are derivative outputs of the parameter table; they ship with
the same license terms as the parameter table.

## Calibration headline (v0.5)

| Benchmark                | n     | AUC    | MCC    | F1     | Threshold       |
|--------------------------|------:|-------:|-------:|-------:|-----------------|
| WaltzDB 2.0 hex          | 1415  | 0.8677 | 0.5970 | 0.7509 | 1.686 (production, rounded from 1.6856 Youden-J)  |
| iAmyP test split         | 277   | 0.8810 | 0.5960 | 0.7500 | 1.686 (production, length-6 sequences) |
| CPAD 2.0 L=7-10 pool     | 242   | 0.8393 | 0.5633 | 0.7681 | per-length Youden-J |
| CPAD 2.0 L=7             | 50    | 0.8738 | 0.7111 | 0.9412 | 1.172 (production) |

Threshold protocol notes. The MCC/F1 values above are computed at the
**production thresholds** that ship in `parameters.yml::length_thresholds`
(1.686 for L=6, 1.172 for L=7) — what a user sees by default running
PMAS on a new sequence. The WaltzDB Youden-J optimum is 1.6856 (the
0.0004-rounded value in the published table costs 0.0018 MCC). Some
prior tools (Aggrescan, AggBERT, Cordax) quote per-benchmark Youden-J
thresholds for apples-to-apples comparison; PMAS at the iAmyP
Youden-J threshold of 1.772 reaches MCC 0.630 / F1 0.767, matching
AggBERT on the same hold-out, but a user running on a length-6
sequence gets the production threshold. We report the production
numbers as the primary headline because that's what the tool delivers
in practice. See `calibration_notes.md` for the full per-length and
per-benchmark threshold table. Length L≥8 falls back to the wide-CI
default 0.6; the score-engine emits a runtime warning in that regime.

WaltzDB hex delta vs v0.4 form: +0.0156 AUC, paired-bootstrap CI 95
[+0.0105, +0.0209]. iAmyP test delta vs v0.4: +0.0236, CI 95
[+0.0123, +0.0363]. CPAD pool delta vs v0.4: +0.0249, CI 95
[+0.0083, +0.0438]. All three deltas statistically significant.

Competitive position: PMAS v0.5 lands at AUC 0.87 / MCC 0.60 / F1 0.75
on WaltzDB 2.0 hex, tied with Cordax on AUC and 3 MCC points ahead.
On the iAmyP test split (apples-to-apples vs AggBERT, 20% hold-out),
MCC 0.63 matches AggBERT outright while remaining a closed-form
four-feature score with no learned model.

## Citation

bioRxiv preprint pending.
