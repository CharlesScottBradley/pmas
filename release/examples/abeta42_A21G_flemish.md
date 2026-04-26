# Aβ42 A21G — Flemish AD with vasculopathy

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `structural_mechanism_dominant`,
> full Δ **−0.0250** (wrong direction relative to in vivo aggregation),
> `break_intro` flip ALPHA → BREAK at position 21, Z-break gap added at
> position 20-21. PMAS reports its applicability domain explicitly
> rather than claiming a capture it cannot make.

## Biological context

The A21G substitution causes a familial AD variant with cerebral
amyloid angiopathy and pre-senile dementia, originally described in
Flemish families (Hendriks et al. 1992, *Nature Genet* 1, 218-221).
Carriers show increased Aβ plaque burden and dementia in the fifth or
sixth decade. The accepted mechanism is upstream of Aβ folding: the
A21G substitution lies within the APP transmembrane domain
juxtamembrane region and increases γ-secretase processing toward
longer Aβ fragments (Aβ42 and Aβ43), which in turn aggregate faster
in the brain (De Jonghe et al. 2001, *Hum Mol Genet* 10, 1665-1671).
The aggregation acceleration is a consequence of producing more
amyloid-prone fragments, not of changing the hex propensity within the
fragment.

This is the canonical case where a hex-propensity model **must** be
honest about the limits of its applicability domain.

## Reproduction

```bash
SEQ="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" A21G
python tools/structural_context.py "$SEQ" A21G --hex-delta -0.025

# WT/MT overlay with the structural-context overlays on
python tools/visualize.py "$SEQ" --mutations A21G \
    --anchor-shading --z-impedance \
    --output abeta42_A21G_flemish_full.png \
    --title "Aβ42 A21G + structural-context overlay"
```

## Output snippets

```text
Full-sequence score:
  WT:    1.3200  (amyloid)
  MT:    1.2950  (amyloid)
  delta: -0.0250  (score down)

Hex-window summary:
  total windows: 37   amyloid WT: 14   amyloid MT: 14
  rescued: 0   created: 0

Hex windows overlapping mutation site (showing largest):
  pos  WT_hex   MT_hex   WT     MT     delta    transition
   18  VFFAED   VFFGED   1.349  1.065  -0.284   unchanged_not
   19  FFAEDV   FFGEDV   1.349  1.065  -0.284   unchanged_not
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
    21     A     G  ALPHA     BREAK     break_intro

  Z-break gaps added:        [20]
  risk level:                high
  narrative tag:             structural_mechanism_dominant
```

## Interpretation

PMAS predicts a small **decrease** in hex propensity for Aβ A21G. This
is the wrong direction relative to the in vivo phenotype, but it is the
right reading of the mechanism PMAS sees: introducing an interior
glycine adds the v0.4 `w_G = 0.30` penalty to every overlapping hex
window, and the LVFFA central core takes the largest hit (`VFFAED →
VFFGED`, delta −0.28). No window is rescued or created at threshold.

If PMAS stopped here, this would be a silent failure: a wrong-direction
small negative delta with no explanation. The structural-context
sidecar fires explicitly. The class flip ALPHA → BREAK at position 21
is a `break_intro` event (high risk), and the Z-impedance scan reports
a new mismatch break at the 20-21 boundary (A drops Z from 8.43 to G's
4.14, more than doubling the squared reflection coefficient |Γ|²
above the 0.20 cutoff). The narrative tag is therefore
`structural_mechanism_dominant`: PMAS is outside its hex-propensity
applicability domain for this mutation, and the user is told so.

The published mechanism (longer Aβ fragments due to upstream APP
γ-secretase processing) is plausibly compatible with the structural
sidecar reading. A glycine introduction at the juxtamembrane edge of
Aβ would be expected to increase backbone flexibility around the
γ-secretase cleavage site. PMAS does not model APP processing, but the
structural sidecar correctly tells the user the mechanism is not in
PMAS's domain.

## Figure

![Aβ42 A21G (Flemish) full structural-context overlay](../canonical_amyloids/figures/abeta42_A21G_flemish_full.png)

The top score panel shows the WT (slate) running modestly above the MT
(crimson) across the central LVFFA core. The shaded blue band marks
the beta-anchor cluster region. The middle delta-bar panel shows blue
(negative) bars across the central core. The lower Z-impedance panel
shows the new break gap as a vertical dashed red line at position 20.5
(between residues 20 and 21), the only position-22-and-earlier impedance
discontinuity in the sequence. A second figure
(`abeta42_A21G_flemish.png`) shows the score panel without the
structural-context overlays for comparison.

## Reference

Hendriks, L. et al. (1992). Presenile dementia and cerebral haemorrhage
linked to a mutation at codon 692 of the β-amyloid precursor protein
gene. *Nature Genet* 1, 218-221.

De Jonghe, C. et al. (2001). Pathogenic APP mutations near the
γ-secretase cleavage site differentially affect Aβ secretion and APP
C-terminal fragment stability. *Hum Mol Genet* 10, 1665-1671.
