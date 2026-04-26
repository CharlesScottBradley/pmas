# PMAS parameter table license

The Apache 2.0 license at `LICENSE` covers the source code in this
repository (engine, REST API, tests, documentation). It does **not**
cover the calibrated PMAS parameter table.

## What this file covers

- `release/parameters.yml` — the v0.5 calibrated 20-residue
  `beta_propensity` and `hydrophobicity` values, the length-aware
  decision thresholds (`length_thresholds`), and the score-function
  hyperparameters under `score_functions::amyloid_v1::parameters`.
- The pre-computed scores in `release/human_proteome_scores.csv` and
  `release/canonical_amyloids/*.csv`, to the extent they are derived
  from the parameter table above.
- Any future calibrated parameter sets that ship under `release/` for
  sibling score functions (M4 folding rate, M7 binding emission,
  M9 kinetics).

## Terms

The PMAS calibrated parameter table is licensed for **non-commercial
research and personal use** at no charge, including:

- Academic research, publication, teaching, and citation.
- Reproducing the published benchmark results for verification.
- Personal study and learning.
- Use within open-source academic tooling that does not generate
  revenue.

Required attribution for any use:

> PMAS parameter table v0.5, calibrated on WaltzDB 2.0 / iAmyP /
> CPAD 2.0. See the project's published GitHub repository.

## Commercial use

Commercial use of the calibrated parameter table — including but not
limited to:

- Embedding the parameter values in a commercial product, service,
  or platform.
- Using the table to generate predictions sold or otherwise monetised.
- Hosting an API that wraps the table for paying users.
- Training a derivative ML model on outputs of the table at scale.

— requires a separate commercial license. Contact via the channel
listed at the project repository for license terms.

## Why a dual-license structure

The closed-form score function and parameter-fitting methodology are
published openly so academia and the security-research community can
audit, reproduce, and extend the work. The calibrated parameter
values themselves are the asset most directly substitutable for a
commercial license fee, which keeps the downstream productisation
path viable while preserving full openness on method.

If you are unsure whether your intended use is commercial, contact
the project before proceeding.

## Warranty

The parameter table is provided **AS IS**, without warranty of any
kind, express or implied. The benchmark performance numbers reported
in `release/calibration_notes.md` are the published characterisation;
out-of-distribution performance is not guaranteed.
