# Aβ42 + lysozyme — applicability boundary for the co-aggregation scorer

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `mixed_compatibility`, max
> pair similarity **0.748**, **0 compatible pairs above threshold**,
> 14 Aβ hotspots and 24 lysozyme hotspots. Lysozyme's high hotspot
> count is a folded-globular-core artefact: lysozyme has a stable
> native fold that buries its hydrophobic side chains, and disease-
> associated lysozyme amyloidosis arises from native-fold
> destabilisation (D67H allele), not from cross-templating. This
> walkthrough is the canonical demonstration of the co-aggregation
> scorer's explicit applicability boundary.

## Biological context

Human lysozyme is a 130-residue glycoside hydrolase with a stable
α + β native fold. The D67H allele causes hereditary lysozyme
systemic amyloidosis (Pepys et al. 1993, *Nature* 362, 553-557).
The disease mechanism is **native-fold destabilisation**: the D67H
substitution disrupts an interior hydrogen bond, lowering the energy
barrier between the native state and a partially unfolded
intermediate that exposes the hydrophobic core to solvent and
nucleates amyloid (Booth et al. 1997, *Nature* 385, 787-793; Dumoulin
et al. 2003, *Nature* 424, 783-788). Wildtype lysozyme does **not**
cross-seed Aβ in vitro, and there is no clinical evidence of
co-deposition in Alzheimer's disease.

PMAS hex-propensity scoring is local: it sees hex windows whose
chemistry is amyloid-prone, regardless of whether those windows are
buried in a native fold or exposed in an unfolded state. Lysozyme's
hydrophobic core therefore registers as 24 hex hotspots above the
amyloid threshold — the same number as several intrinsically
disordered amyloidogens — even though the in-vivo behaviour is
folded-core protection, not amyloid templating. This walkthrough is
the worked example of that applicability boundary.

## Reproduction

```bash
ABETA="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
LYS=$(awk '/^>lysozyme/{p=1; next} /^>/{p=0} p' \
    release/canonical_amyloids/canonical_amyloids.fasta | tr -d '\n')

python tools/coaggregation_scorer.py "$ABETA" "$LYS" \
    --label-a abeta42 --label-b lysozyme_d67h
```

## Output snippets

```text
Hotspot counts (hex windows >= hex threshold):
  A: 14
  B: 24

Pair similarity aggregates:
  total pairs:               336
  compatible pairs:          0
  max similarity:            0.7476
  mean top-10 similarity:    0.7348
  asymmetric A->B:           0.6772  (A as template, B as substrate)
  asymmetric B->A:           0.7020  (B as template, A as substrate)

Top compatible pairs (by similarity):
  A_pos  A_hex   B_pos  B_hex      sim   class    chem      id  compat
     36  VGGVVI     54  YGIFQI   0.748   0.667   0.952   0.333  no
     17  LVFFAE     79  LSCSAL   0.745   0.667   0.945   0.333  no
     17  LVFFAE    107  RAWVAW   0.741   0.667   0.979   0.167  no
     16  KLVFFA    108  AWVAWR   0.739   0.667   0.972   0.167  no

Narrative tag:   mixed_compatibility
```

## Interpretation

The chemistry-and-class similarity surface fires on lysozyme's
hydrophobic core just as it fires on amyloid templates. The top
hex-pair `VGGVVI ↔ YGIFQI` scores 0.748 — close to the 0.75 compat
threshold but just below — and the next four pairs cluster around
0.74 with similar class-match (4 of 6) and chemistry similarity
(0.94-0.98). **Zero pairs cross the compat threshold of 0.75**; the
narrative tag is `mixed_compatibility`, not `cross_seeding_compatible`.
This is the right answer at the chemistry level: the chemistry is
similar, but not as similar as Aβ + α-syn (whose top pair scores
0.864 and which has 5 compatible pairs).

The crucial caveat is independent of the calibration: PMAS does not
model **solvent accessibility**. The 24 lysozyme hex hotspots are
buried in the native fold and never see the Aβ template under
physiological conditions. The disclosure note that ships with every
co-aggregation report is therefore the load-bearing piece of
documentation here:

> Note: cross-seeding compatibility reports CHEMISTRY and CLASS match
> between hex hotspots only. Solvent accessibility, native-fold
> protection, and disorder propensity are not modelled. Combine with
> disorder predictors and structural data for in-vivo prediction.

For a globular protein like lysozyme, the user should:

1. **Check disorder predictions** (IUPred, PONDR, MobiDB) on the
   sequence. Lysozyme is fully ordered; intrinsically disordered
   amyloidogens (Aβ, α-syn, tau, IAPP) are wholly or largely
   disordered.
2. **Check structural context** (PDB, AlphaFold). Lysozyme has a
   resolved structure (PDB: 1LZ1, 1LZ4); its hex hotspots
   correspond to buried β-sheet strands and α-helices.
3. **Apply the structural-context sidecar** at the mutation site
   (lysozyme D67H) — see `release/canonical_amyloids/figures/lysozyme_d67h_human.png`
   and `release/canonical_amyloids/ANNOTATIONS.md`. The disease
   allele is a destabilising substitution, not a hex-propensity
   change at the mutation site.

The honest scope of the v1 co-aggregation scorer is "two
intrinsically disordered or partially unfolded sequences". For
folded globular proteins it computes a chemistry-level
compatibility score that does not translate to in-vivo cross-
seeding probability. This is documented in the module docstring
and the diagnostic note. M7 (binding emission) is the future
sibling stub in `release/parameters.yml` that would close the gap
by adding solvent-exposure-propensity as a fifth feature.

## Reference

Pepys, M.B. et al. (1993). Human lysozyme gene mutations cause
hereditary systemic amyloidosis. *Nature* 362, 553-557.

Booth, D.R. et al. (1997). Instability, unfolding and aggregation
of human lysozyme variants underlying amyloid fibrillogenesis.
*Nature* 385, 787-793.

Dumoulin, M. et al. (2003). A camelid antibody fragment inhibits
the formation of amyloid fibrils by human lysozyme.
*Nature* 424, 783-788.
