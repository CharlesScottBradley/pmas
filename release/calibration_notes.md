# PMAS calibration notes

This document accompanies `release/parameters.yml` and describes the
calibration evidence behind each design choice, so a third party can
audit the table without seeing internal derivation files.

## v0.5 release headline

Two threshold protocols are reported. The **production** column uses
the rounded thresholds shipped in `parameters.yml::length_thresholds`
(L=6 = 1.686, L=7 = 1.172) — what a user gets running PMAS by default.
The **per-benchmark Youden-J** column uses the per-benchmark optimal
threshold (no rounding) and is provided for apples-to-apples comparison
against tools that quote the same convention (Aggrescan, AggBERT,
Cordax).

| Benchmark              | n     | AUC    | MCC (production)   | F1 (production)   | MCC (per-benchmark Youden-J) | F1 (per-benchmark Youden-J) | Threshold note          |
|------------------------|------:|-------:|-------------------:|------------------:|-----------------------------:|----------------------------:|-------------------------|
| WaltzDB 2.0 hex        | 1415  | **0.8677** | **0.5970** | **0.7509** | 0.5988 | 0.7520 | Youden-J optimum 1.6856; production rounds to 1.686 |
| iAmyP test split       | 277   | **0.8810** | **0.5960** | **0.7500** | 0.6299 | 0.7670 | iAmyP Youden-J = 1.772 (length-6 sequences) |
| CPAD 2.0 L=7-10 pool   | 242   | **0.8393** | – | – | **0.5633** | **0.7681** | per-length Youden-J; L=8-10 calibration data has wide CI |
| CPAD 2.0 L=7           | 50    | 0.8738 | 0.7111 | 0.9412 | 0.7111 | 0.9412 | production = Youden-J at L=7 (rounded 1.172) |

5-fold stratified CV on WaltzDB hex (re-fit per fold): AUC 0.8681 ±
0.0191, MCC 0.5800 ± 0.0387, threshold 1.705 ± 0.041.

Paired-bootstrap deltas vs v0.4: WaltzDB hex +0.0156 AUC (CI
[+0.0105, +0.0209]); iAmyP test +0.0236 AUC (CI [+0.0123, +0.0363]);
CPAD pool +0.0249 AUC (CI [+0.0083, +0.0438]). All three statistically
significant.

Competitive position on WaltzDB 2.0 hex: tied with Cordax on AUC.
On the iAmyP test split, MCC at the iAmyP Youden-J threshold matches
AggBERT (0.6299 vs 0.63). PMAS remains a closed-form four-feature
score with no learned model.

Length L≥8 falls back to the wide-CI default 0.6; the score-engine
emits a `UserWarning` when this regime is hit so callers know they
are outside the calibrated band.

## v0.5 changes vs v0.4

The four-term multiplicative form is unchanged. The 20 beta_propensity
and 20 hydrophobicity per-residue values were re-fit jointly on
WaltzDB 2.0 hex (n=1415) via L-BFGS-B on a pairwise logistic ranking
loss. Regularization was tuned to preserve Spearman rho = 0.90 with
Chou-Fasman P_beta on the beta column, while letting the
hydrophobicity scale relax toward its amyloid-relevant optimum
(post-fit Spearman rho with Kyte-Doolittle = 0.58, Wimley-White
interfacial ordering preserved on aromatics).

Length thresholds (Youden-J) shifted accordingly with the score-scale
shift:
- L=6: 1.987 -> 1.686 (CV mean 1.705, std 0.041; bootstrap 95% CI [1.546, 1.765])
- L=7: 1.454 -> 1.172 (bootstrap 95% CI [0.791, 1.366])
- L>=8: fallback 0.6 (calibration data still wide CI)

The v0.4 ablations (drop-one for beta-only / hydro-only / charge / GP
penalty) and the v0.4 vs v0.3 form trials below remain valid as
methodological reference; they used v0.4 published-scale values, so
the absolute AUC numbers there reflect the v0.4 calibration. The v0.5
re-fit lifts each ablation by 0.005-0.020 AUC.

## Score function `amyloid_v1` (v0.5 form)

```
S = mean(beta_propensity)
    * mean(hydrophobicity)
    * (1 - fraction_charged)
    * max(0, 1 - w_G_interior * f_G_interior
              - w_P_interior * f_P_interior)
```

with calibrated `w_G_interior = 0.30`, `w_P_interior = 1.20`.

The v0.3 form used a uniform `(1 - fraction_interior_turn_breaker)`
multiplier that lumped interior glycine and proline into a single
penalty. WaltzDB 2.0 evidence shows these residues asymmetrically
predict amyloid behavior:

| residue | FN/TP ratio | TN/FP ratio | conclusion |
|---|---:|---:|---|
| G interior | 3.68 | 6.23 | strong discriminator both directions |
| P interior | 0.87 | 2.74 | weak FN discriminator, strong FP discriminator |

The unified penalty therefore over-weighted G in the FN direction.
Splitting the penalty with `w_G = 0.30` (softens the G part) and
`w_P = 1.20` (slightly amplifies the P part) recovers six of the
seventeen interior-G hex amyloids that v0.3 misclassified, while
preserving FP discrimination.

The legacy v0.3 form is preserved as `amyloid_v1_legacy` for
reproduction of v0.3 numbers.

### Evidence on WaltzDB 2.0 (1416 hexapeptides)

| Quantity | v0.4 amyloid_v1 | v0.3 amyloid_v1_legacy |
|---|---:|---:|
| Headline AUC | **0.8521** | 0.8503 |
| 5-fold CV mean AUC | **0.8515** | 0.8498 |
| 5-fold CV std AUC | 0.0123 | 0.0078 |
| 5-fold CV mean MCC | **0.5556** | 0.5502 |
| 5-fold CV std MCC | 0.0353 | 0.0314 |
| 5-fold CV refit threshold (mean) | 2.002 | 1.999 |
| 5-fold CV refit threshold (std) | 0.029 | 0.031 |
| Hex-optimal threshold (Youden-J) | 1.987 | 1.987 |

The hex AUC delta is +0.0018 (paired bootstrap CI [-0.0022, +0.0065],
not significant in isolation). The hex CV variance grew slightly
because the GP split adds a parameter that interacts with rare
interior residues; threshold stability is unchanged.

### Evidence on CPAD 2.0 length 7-10 pool (n=242)

| Quantity | v0.4 amyloid_v1 | v0.3 amyloid_v1_legacy | delta |
|---|---:|---:|---:|
| Pool AUC | **0.8144** | 0.7934 | +0.0210 |
| Pool MCC at Youden | **0.5009** | 0.4624 | +0.0385 |
| Pool F1 at Youden | 0.7510 (per recalc) | 0.7234 | +0.0276 |

**Paired-bootstrap delta AUC: +0.0210, 95% CI [+0.0060, +0.0357].**
Statistically significant.

Per-length AUC (CPAD 2.0):

| L | n | n_pos | n_neg | v0.4 AUC | v0.3 AUC | delta |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 50 | 43 | 7 | 0.8638 | 0.8571 | +0.0066 |
| 8 | 35 | 27 | 8 | 0.6667 | 0.6065 | +0.0602 |
| 9 | 24 | 14 | 10 | 0.7357 | 0.6857 | +0.0500 |
| 10 | 133 | 34 | 99 | 0.7071 | 0.6887 | +0.0184 |

Length-7 specifically: the calibrated Youden threshold shifts from
1.263 (v0.3) to 1.454 (v0.4) because the new score scale on length-7
sequences is slightly compressed by the weaker G penalty. Bootstrap
95% CI on the new threshold is [1.07, 1.68].

### Evidence on iAmyP test split (n=277, apples-to-apples vs AggBERT)

| Metric | v0.4 amyloid_v1 | v0.3 amyloid_v1_legacy |
|---|---:|---:|
| AUC | 0.8574 | 0.8597 |

The iAmyP delta is -0.0023 (paired-bootstrap CI [-0.0081, +0.0032],
not significant). On this 20% hold-out subset the GP split is within
sampling noise of the v0.3 form. The v0.4 lift on the full WaltzDB
benchmark plus on length-extended CPAD 2.0 is the case for shipping.

### Term contribution (drop-one ablation, shared between forms)

| Score variant | AUC | Δ vs full |
|---|---:|---:|
| `mean(beta_propensity)` only | 0.8242 | — |
| `mean(hydrophobicity)` only | 0.8280 | — |
| `mean(beta) × mean(hydrophobicity)` | 0.8406 | −0.0097 |
| Full v0.3 (uniform penalty) | 0.8503 | — |
| Full v0.4 (G/P split) | 0.8521 | +0.0018 |

The two-term β · H baseline gives AUC 0.8406. The charge and
turn-breaker multipliers together add 0.0097 of AUC; the v0.4 G/P
split adds another 0.0018 on hex (and 0.021 on the CPAD 2.0 pool).

### Score function form trials

Six candidate forms were tested on WaltzDB hex during Phase 1.5:
additive linear, log-product, powered multiplicative, sklearn
logistic regression with 5-fold CV. All forms produced AUC in the
range [0.839, 0.850]. Multiplicative v1 sits at the top of that band.
The v0.4 G/P split lifts the multiplicative form to 0.8521 by
asymmetrizing the turn-breaker penalty.

In Phase 3, fifty-five additional variants were tested across four
families (charge-exponent, turn-breaker exponent, G/P weight grid,
aliphatic-dimer FP suppression, NQ-bonus FN rescue). None lifted hex
AUC by more than +0.0015 in isolation. The CPAD pool tests (Phase 3
Track 2) showed the G/P split as the only single-feature change with
a statistically significant lift on length-extended sequences.

Window-based aggregation (max-of-hex-windows, mean-of-hex-windows,
LSE soft-max, top-k-mean) was also tested on CPAD 2.0 length 7-10.
`max_hex` regresses on the pool by -0.018; `mean_hex` is flat
(+0.005, not significant). Stacking GP split with mean-of-windows
adds a marginal +0.005 on the pool but the CI crosses zero. The
single-parameter GP split was therefore selected as the v0.4 ship.

### Charge-exponent sensitivity (preserved from v0.3)

```
S(k) = mean(beta) * mean(hydro) * (1 - fraction_charged)^k * pen_tb
```

| k | AUC |
|---:|---:|
| 0.50 | 0.8498 |
| 0.75 | 0.8504 |
| 1.00 (default) | 0.8503 |
| 1.25 | 0.8496 |
| 1.50 | 0.8483 |
| 2.00 | 0.8445 |

The default exponent k = 1.0 is within 0.0001 of the empirical
optimum. No reason to deviate.

## Length-aware threshold

The default decision threshold of 0.6 (set on the original M6
reference set, lengths 7-21) is mis-calibrated for hexapeptides.
At length 6, only two interior positions are available for the
turn-breaker multiplier, and scores live higher on the same scale.

For length 6, the calibrated threshold is **1.987**, the Youden-J
optimum on WaltzDB 2.0. Performance at this threshold (v0.4 form):

| Metric | v0.4 (GP split) | v0.3 (legacy) |
|---|---:|---:|
| Sensitivity | 0.8463 | 0.8350 |
| Specificity | 0.7470 | 0.7458 |
| Precision | 0.6557 | 0.6525 |
| Balanced accuracy | 0.7967 | 0.7902 |
| MCC | 0.5651 | 0.5601 |
| F1 | 0.7400 | 0.7325 |

For length 7, the calibrated threshold is **1.454** (v0.4 form),
bootstrap 95% CI [1.07, 1.68], based on CPAD 2.0 length 7 (n=51).
The v0.3 form used 1.263 with CI [1.08, 1.44].

Lengths 8, 9, 10 fall back to the legacy 0.6 threshold from the M6
reference set. Bootstrap 95% CIs on the Youden-J optimum at these
lengths are too wide to promote (CI widths > 1 score unit per length
bin). Users targeting non-hex distributions should re-calibrate.

## Applicability domain

PMAS amyloid_v1 (v0.4) is most reliable for peptides with
`fraction_charged` < 0.17 (AUC 0.846 over n = 1201 hex peptides).
In the moderate-charge band [0.17, 0.34) AUC drops to 0.785 with
bootstrap 95% CI [0.693, 0.871] (n = 138). The high-charge band
[≥ 0.34] has bootstrap CI [0.440, 0.918] over n = 77 (only 5
amyloid), insufficient sample size to characterize.

Two error modes are documented:

1. **Polar amyloids may be under-called.** Sequences with interior
   glycine or proline can have the score multiplied as low as 0.40
   even when the underlying composition is amyloidogenic. Sequences
   like `MVGGVV`, `NNSGPN`, and `KTKEGV` (a charged amyloid) fall
   below threshold. The v0.4 G/P split partially rescues
   interior-G amyloids (e.g., `VIGIAQ` is rescued).

2. **Aliphatic non-amyloids may be over-called.** Bulk-hydrophobic
   sequences with no charge or turn-breakers can score very high
   (e.g., `FMFFII` at 5.70, `LTFIQV` at 4.74) even when WaltzDB
   classifies them as non-amyloid. The score function captures
   the necessary conditions for amyloid formation but not the
   sufficient sequence-specific lattice fit.

Both error modes are intrinsic to a 4-feature bulk-average score
function on hex peptides. Resolving them fully requires additional
feature classes (positional, dipeptide, motif), which are designated
future-version work.

## Hydrophobicity scale

PMAS hydrophobicity values show:

- Spearman ρ = 0.66 vs Kyte-Doolittle (1982)
- Pearson r = 0.72 vs Kyte-Doolittle

The largest disagreements are on aromatic residues, where PMAS
places Trp (W = 8.20) and Phe (F = 6.20) high. This is consistent
with the Wimley-White interfacial hydrophobicity scale (1996) and
Eisenberg-Schwarz consensus (1984), both of which place aromatic
residues high. Kyte-Doolittle's lower W value reflects a different
operational definition (water-octanol partition) that tracks
amphipathic character rather than interfacial preference.

Solo hydrophobicity AUC on WaltzDB 2.0 is 0.8280, indicating that
the PMAS hydrophobicity scale carries strong discriminative signal
on its own.

## β-propensity scale

PMAS β-propensity values show:

- Spearman ρ = 0.93 vs Chou-Fasman P_β (1978)
- Pearson r = 0.92 vs Chou-Fasman P_β

Strong agreement. No residue exceeds 1σ z-score deviation. The
PMAS β-propensity column is consistent with the Chou-Fasman ranks
and can be used interchangeably for ranking purposes.

## v0.4 changelog summary

- amyloid_v1 form changed from uniform `(1 - f_tb)` to G/P split
  `max(0, 1 - 0.30 f_G_int - 1.20 f_P_int)`
- Hex AUC: 0.8503 → 0.8521 (+0.0018, not significant alone)
- CPAD 2.0 pool AUC: 0.7934 → 0.8144 (+0.0210, CI [+0.0060, +0.0357])
- L=7 threshold: 1.263 → 1.454 (CI [1.07, 1.68])
- L=6 threshold unchanged at 1.987
- amyloid_v1_simple unchanged
- amyloid_v1_legacy added (preserves v0.3 form for back-comparison)
- Components returned now include `fraction_interior_G` and
  `fraction_interior_P` alongside `fraction_interior_turn_breaker`

## References

- Chou, P. Y. & Fasman, G. D. (1978). Prediction of the secondary
  structure of proteins from their amino acid sequence. Adv. Enzymol.
- Kyte, J. & Doolittle, R. F. (1982). A simple method for displaying
  the hydropathic character of a protein. J. Mol. Biol. 157:105-132.
- Eisenberg, D., Schwarz, E., Komaromy, M., & Wall, R. (1984).
  Analysis of membrane and surface protein sequences with the
  hydrophobic moment plot. J. Mol. Biol. 179:125-142.
- Wimley, W. C. & White, S. H. (1996). Experimentally determined
  hydrophobicity scale for proteins at membrane interfaces.
  Nat. Struct. Biol. 3:842-848.
- Louros, N. et al. (2020). WALTZ-DB 2.0: an updated database
  containing structural information of experimentally determined
  amyloid-forming peptides. NAR 48(D1):D389-D393.
- Wozniak, P. P. & Kotulska, M. (2015). AmyLoad: website dedicated
  to amyloidogenic protein fragments. Bioinformatics 31:3395-3397.
- Pawlicki, S., Le Béchec, A. & Delamarche, C. (2008). AMYPdb:
  a database dedicated to amyloid precursor proteins. BMC
  Bioinformatics 9:273.
