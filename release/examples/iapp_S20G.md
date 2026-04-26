# IAPP S20G — Japanese early-onset type 2 diabetes

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `structural_mechanism_dominant`,
> full Δ **−0.0227**, **1 rescued** amyloid hex window
> (`LVHSSN → LVHSGN`, threshold-crossing in WT but not MT), `break_intro`
> flip CAP → BREAK at position 20. PMAS reports its applicability
> boundary explicitly via the structural sidecar.

## Biological context

The S20G substitution in mature human islet amyloid polypeptide
(amylin / IAPP) was identified in a Japanese cohort with early-onset
type-2 diabetes (Sakagashira et al. 1996, *Diabetes* 45, 1279-1281).
In vitro, S20G-amylin fibrillises faster than wildtype and is more
cytotoxic to pancreatic β-cells (Sakagashira et al. 2000,
*Am J Pathol* 157, 2101-2109; Cao et al. 2012,
*J Mol Biol* 421, 282-295). The accepted mechanism is increased
conformational flexibility in the central amphipathic region around
the GSGNH segment, which lowers the barrier to forming the central
NFGAIL aggregation core. The mechanism is conformational, not a
direct hex-propensity change at the NFGAIL motif.

This is the second canonical disease mutation where PMAS's local
hex-propensity surface does not capture the in vivo direction.

## Reproduction

```bash
# K-starting mature peptide numbering (literature S20G refers to
# residue 20 of the mature 37-residue amylin peptide)
SEQ="KCNTATCATQRLANFLVHSSNNFGAILSSTNVGSNT"

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" S20G
python tools/structural_context.py "$SEQ" S20G --hex-delta -0.023

python tools/visualize.py "$SEQ" --mutations S20G \
    --anchor-shading --z-impedance \
    --output iapp_S20G_full.png \
    --title "IAPP S20G + structural-context overlay"
```

## Output snippets

```text
Full-sequence score:
  WT:    1.2993  (amyloid)
  MT:    1.2766  (amyloid)
  delta: -0.0227  (score down)

Max-hex window:
  WT:  pos   12  LANFLV  score 2.6509
  MT:  pos   12  LANFLV  score 2.6509   (unchanged)

Hex-window summary:
  total windows: 31   amyloid WT: 9   amyloid MT: 8
  rescued: 1   created: 0

Hex windows overlapping mutation site (showing largest):
  pos  WT_hex   MT_hex   WT     MT     delta    transition
   16  LVHSSN   LVHSGN   1.753  1.662  -0.091   rescued
   17  VHSSNN   VHSGNN   1.261  1.015  -0.246   unchanged_not
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
    20     S     G  CAP       BREAK     break_intro

  risk level:                high
  narrative tag:             structural_mechanism_dominant
```

## Interpretation

PMAS predicts a small **decrease** in hex propensity for IAPP S20G.
The maximum-hex window (`LANFLV` at position 12) is unchanged because
it lies upstream of the mutation. The most diagnostic local effect is
that the `LVHSSN` window (position 16, score 1.75 in WT) drops to
`LVHSGN` (score 1.66 in MT), which crosses the 1.686 threshold from
above to below — the only **rescued** amyloid hex window in the panel.
This is PMAS's faithful reading of the substitution: replacing serine
with glycine adds the v0.4 interior-G penalty across the six
overlapping hex windows.

The structural-context sidecar fires the diagnostic. CAP → BREAK at
position 20 is a `break_intro` event (high risk), the same flip kind
that the Aβ A21G Flemish case carries. The narrative tag
`structural_mechanism_dominant` tells the user that PMAS is outside
its hex-propensity applicability domain. The published mechanism
(GSGNH conformational flexibility) is consistent with the
chain-break-introduction signal.

The Aβ Flemish (A21G), α-syn (A53T), and IAPP (S20G) cases together
form a triad of conformational/processing mutations whose biology is
upstream of, or outside of, the local hex propensity that PMAS scores.
All three classify as `structural_mechanism_dominant` under the
sidecar. This is the canonical applicability boundary for the v0.5
calibration.

## Figure

![IAPP S20G full structural-context overlay](../canonical_amyloids/figures/iapp_S20G_full.png)

The score panel shows the WT (slate) running modestly above the MT
(crimson) across the central LVHSS region (positions 16-20). The
shaded blue band marks the beta-anchor cluster around the NFGAIL
core (positions 24-28), which is unchanged. The middle delta-bar
panel shows blue (negative) bars across positions 15-22, with the
largest at position 17 (`VHSSNN → VHSGNN`, delta −0.246). The lower
Z-impedance panel sits at the same baseline for both WT and MT (no
gap-level change here because S and G have similar Z values, but the
class-flip signal is the diagnostic). The mutation residue letter
flips from green (CAP, S) to purple (BREAK, G) on the x-tick strip.

## Reference

Sakagashira, S. et al. (1996). Missense mutation of amylin gene
(S20G) in Japanese NIDDM patients. *Diabetes* 45, 1279-1281.

Sakagashira, S. et al. (2000). S20G mutant amylin exhibits increased
in vitro amyloidogenicity and increased intracellular cytotoxicity
compared to wild-type amylin. *Am J Pathol* 157, 2101-2109.

Cao, P. et al. (2012). Sensitivity of amyloid formation by human
islet amyloid polypeptide to mutations at residue 20.
*J Mol Biol* 421, 282-295.
