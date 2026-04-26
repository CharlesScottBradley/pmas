# Aβ42 E22Q — Dutch HCHWA

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `hex_propensity_mild_softening`,
> full Δ **+0.0409**, **2 created** amyloid hex windows, max-hex shifts
> from `IIGLMV` (C-terminal cluster) to `LVFFAQ` (mutated central core).
> This is the cleanest single-mutation demonstration of the PMAS toolchain.

## Biological context

Hereditary cerebral haemorrhage with amyloidosis, Dutch type (HCHWA-D),
is caused by the E22Q substitution in Aβ. Carriers present with
recurrent cerebral haemorrhage from cerebral amyloid angiopathy and
early-onset Alzheimer-type dementia. In vitro, Aβ42 E22Q fibrillises
faster than wildtype and seeds vascular amyloid efficiently
(Levy et al. 1990, *Science* 248, 1124-1126;
Wattendorff et al. 1995, *J Neurol Neurosurg Psychiatry* 58, 699-705;
Tsubuki et al. 2003, *Lancet* 361, 1957-1958). The accepted mechanism is
loss of the negatively charged glutamate, which removes a Coulombic
penalty against side-by-side strand stacking in the central LVFFA core.

## Reproduction

```bash
SEQ="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"

# Step 1 — wildtype score (single number plus components)
python tools/score_engine.py --sequence "$SEQ"

# Step 2 — mutation effect (full delta, max-hex shift, hex windows)
python tools/mutation_scorer.py "$SEQ" E22Q

# Step 3 — structural-context sidecar (class flip, Z, anchors, narrative)
python tools/structural_context.py "$SEQ" E22Q --hex-delta 0.041

# Step 4 — WT / MT overlay PNG (canonical figure shipped at)
#   release/canonical_amyloids/figures/abeta42_E22Q_dutch.png
python tools/visualize.py "$SEQ" --mutations E22Q \
    --output abeta42_E22Q_dutch.png \
    --title "Aβ42 wildtype vs E22Q (Dutch HCHWA)"
```

## Output snippets

```text
Full-sequence score:
  WT:    1.3200  (amyloid)
  MT:    1.3609  (amyloid)
  delta: +0.0409  (score up)

Max-hex window:
  WT:  pos   31  IIGLMV  score 2.6202
  MT:  pos   17  LVFFAQ  score 2.7186

Hex-window summary:
  total windows: 37   amyloid WT: 14   amyloid MT: 16
  rescued: 0   created: 2
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
    22     E     Q  ALPHA     CAP       softening

  risk level:                medium
  narrative tag:             hex_propensity_mild_softening
```

## Interpretation

PMAS captures the published direction cleanly. The Q substitution at
position 22 is hex-propensity-favoured for two reasons. First, glutamate
contributed to the charge-fraction term in the LVFFAE hex; replacing it
with Q drops `f_charged` by 1/6 = 0.167 across all six windows that
overlap position 22, and the (1 − f_charged) factor lifts the score by
~17%. Second, Q has slightly higher mean β-propensity than E. The result
is not just a lifted score but two newly created amyloid hex windows
(`VFFAQD` and `FFAQDV`), which both cross the 1.686 threshold despite
being subthreshold in wildtype. The maximum-hex window flips from the
C-terminal `IIGLMV` cluster to the mutated central `LVFFAQ` window
(score 2.72), consistent with the central LVFFA-region role
documented in the cross-β fibril cores of multiple Aβ disease
mutations.

The structural-context sidecar reports the ALPHA → CAP flip as
`softening` and the overall risk level as `medium`. This is consistent
with the hex result: PMAS is not missing a structural failure mode here
but reports a low-magnitude class shift alongside a strong hex signal.
The narrative tag `hex_propensity_mild_softening` is the right label.

## Figure

![Aβ42 E22Q (Dutch) WT/MT overlay](../canonical_amyloids/figures/abeta42_E22Q_dutch.png)

The lower delta-bar panel shows the cluster of green (positive) bars
across the central core. The vertical dotted line at position 22 marks
the mutation site. The MT (crimson) curve overshoots the WT (slate)
across the seven-residue window centred on the mutation.

## Reference

Levy, E. et al. (1990). Mutation of the Alzheimer's disease amyloid
gene in hereditary cerebral hemorrhage, Dutch type.
*Science* 248, 1124-1126.

Tsubuki, S. et al. (2003). Dutch, Flemish, Italian, and Arctic
mutations of APP and resistance of Aβ to physiologically relevant
proteolytic degradation. *Lancet* 361, 1957-1958.
