# Canonical amyloid figure gallery

Reference PMAS hex-window profile plots for the ten curated canonical
amyloid sequences plus six disease-mutation overlays, three
structural-context showcase plots, one component-breakdown panel, one
tauopathy mutation overlay, and one polyglutamine applicability-
boundary ladder.

All plots produced under PMAS v0.5 by `tools/visualize.py`. Threshold
line at 1.686 (Youden-J on WaltzDB 2.0). Hex windows above threshold
shaded in red. PNGs at 150 DPI; rasterizable to higher resolution by
running the same command with `--dpi 300`.

Sequences ≤80 aa carry per-position residue letters with the residue
class (Chou-Fasman 1974 + Cβ-branching) encoded as the letter color:
orange (ALPHA: charged + linear hydrophobic), steel blue (BETA:
Cβ-branched + aromatic + thiol), green (CAP: small polar), purple
(BREAK: G/P), near-black (EITHER: H). Mutated positions are bolded red.
The `_full.png` showcase plots additionally shade beta-anchor cluster
regions on the score panel and add a per-residue mechanical-impedance
panel beneath the score curve (with vertical dashed red lines marking
impedance discontinuities above the |Γ|² > 0.20 threshold).

## Single-sequence canonical amyloids (10)

| File | Sequence | Length | Notes |
|---|---|---:|---|
| `abeta42.png` | Abeta42 (P05067 res 672-713) | 42 | Two clear amyloid regions: KLVFFA core (pos 16-21), C-terminal IIGLMV cluster (pos 31-36). |
| `iapp_mature_human.png` | Mature human IAPP (P10997 res 33-69) | 37 | NFGAIL aggregation core visible. |
| `alpha_synuclein_human.png` | Human alpha-synuclein full length (P37840) | 140 | NAC region GVATVA / GVTAVA hits show as two amyloid-band peaks ~50-75. |
| `tau_2n4r_human.png` | Human tau 2N4R (P10636-8) | 441 | VQIVYK and VQIINK paired-helical-filament cores visible as sharp peaks in the C-terminal half. |
| `ttr_mature_human.png` | Mature human transthyretin (P02766 res 21-147) | 127 | TIAALL / YTIAAL beta-sheet core in the F strand. |
| `prp_human_23_230.png` | Mature human prion protein PrP (P04156 res 23-230) | 208 | Palindromic AGAAAAGA (residues ~113-120) and AGAVVGGLG show as the dominant amyloid bands. |
| `beta2m_mature_human.png` | Mature human beta-2-microglobulin (P61769 res 21-119) | 99 | LNCYVS / HVTLSQ bands visible. |
| `huntingtin_exon1_q21_canonical.png` | Huntingtin exon 1 reference Q21 (P42858 res 1-90) | 90 | Demonstrates the polyQ applicability boundary: the QQQQQQ block scores below threshold under hex propensity alone. M9-class kinetic extension would close this gap; flagged in `ANNOTATIONS.md`. |
| `sup35_nm_yeast.png` | Sup35 NM yeast prion-forming domain (P05453 res 1-253) | 253 | Q/N-rich N-domain scores subthreshold under hex propensity; M-domain hits dominate (same applicability story as huntingtin). |
| `lysozyme_d67h_human.png` | Human lysozyme C with D67H mutation (P61626 res 19-148 D67H) | 130 | Destabilization-driven amyloidosis allele. PMAS does not register the D67H position itself as an amyloid hex hotspot; the disease is structural, not hex-driven. M7 emission readout territory. |

## Disease-mutation comparison plots (6)

WT/MT overlay format: top panel shows wildtype (dark slate) and mutant
(crimson) score curves; bottom panel shows the position-by-position
delta (MT - WT). Mutated residues highlighted red on the residue strip.
The class-color of every other residue indicates its Chou-Fasman class.

| File | Mutation | Disease | Hex Δ | Structural narrative tag | What PMAS captures |
|---|---|---|---:|---|---|
| `abeta42_E22Q_dutch.png` | Aβ42 E22Q | HCHWA-Dutch | +0.041 | hex_propensity_mild_softening | Strong increase. Two new amyloid hex windows created (VFFAED -> VFFAQD and FFAEDV -> FFAQDV). Max-hex shifts to LVFFAQ at position 17. PMAS captures the published in vitro acceleration cleanly. ALPHA->CAP class flip is mild. |
| `abeta42_E22G_iowa.png` | Aβ42 E22G | HCHWA-IA-Iowa | +0.017 | mixed_mechanisms | Smaller increase. Charge fraction drop from removing E gives positive delta but the interior G penalty partially offsets it. Direction matches literature. ALPHA->BREAK class flip raises a structural risk flag (chain-break introduction). |
| `abeta42_E22K_italian.png` | Aβ42 E22K | AD with vasculopathy | +0.011 | hex_propensity_dominant | Charge swap E->K with no class change. Negative control: PMAS captures the dominant mechanism cleanly with no structural-mechanism risk flag. |
| `abeta42_A21G_flemish.png` | Aβ42 A21G | AD with vasculopathy | -0.025 | structural_mechanism_dominant | Negative hex delta combined with ALPHA->BREAK class flip. PMAS misses the in vivo aggregation increase because the mechanism is upstream APP processing (longer Aβ fragments), not hex propensity. The structural risk flag fires correctly. |
| `alpha_synuclein_A53T_familial_PD.png` | α-syn A53T | early-onset familial PD | -0.002 | structural_mechanism_dominant | Hex score essentially flat. ALPHA->BETA class flip (Cβ-branched T introduction in a helix-favoring context) raises the structural risk flag. The in vitro acceleration is conformational (helix destabilization gating NAC exposure), which hex propensity does not see. AggBERT, Cordax, Aggrescan, and TANGO all share this direction failure for the same reason; PMAS now flags it explicitly. |
| `iapp_S20G_japanese_t2d.png` | IAPP S20G | early-onset T2D (Japanese cohort) | -0.022 | structural_mechanism_dominant | Negative hex delta combined with CAP->BREAK class flip. Same story as the Flemish A21G case: chain-break introduction raises the structural risk flag while PMAS predicts a slight aggregation decrease at hex level. |

## Structural-context showcase plots (3)

`_full.png` plots use the same WT/MT overlay format and additionally
shade beta-anchor cluster regions on the score panel and append a
per-residue mechanical-impedance panel below the delta strip. They are
the canonical demonstration of the Layer 3 slot 3 sidecar.

| File | Showcased mutation | What it shows |
|---|---|---|
| `abeta42_A21G_flemish_full.png` | Aβ42 A21G | Beta-anchor cluster band visible across the central LVFFA core. The Z panel registers a new impedance-mismatch break at the 21->22 boundary because A->G drops Z from 8.43 to 4.14. The hex curve barely shifts; the structural sidecar is the entire signal. |
| `alpha_synuclein_A53T_full.png` | α-syn A53T | Wide beta-anchor band across the GVATVA / GVTAVA NAC core. The Z panel shows existing breaks across the disordered N-terminus and a small Z bump at the mutation site. PMAS hex curve is essentially identical between WT and MT; the structural-class flip flag (ALPHA->BETA) is the diagnostic. |
| `iapp_S20G_full.png` | IAPP S20G | Strong beta-anchor cluster around the NFGAIL aggregation core. The Z panel shows a new break at the 20->21 boundary from S->G impedance drop. The mutation site overlay highlights the CAP->BREAK class flip. |

## Component-breakdown panel (1)

| File | Sequence | Description |
|---|---|---|
| `abeta42_components.png` | Aβ42 | Five-panel breakdown: PMAS hex score with amyloid region shaded; mean β-propensity per hex window; mean hydrophobicity per hex window; fraction charged per window; interior G/P fraction (stacked bars). Useful for explaining why PMAS gives a particular score where it does. |

## Adoption-case showcase plots (2)

These two plots accompany the additional examples in
`release/examples/` and demonstrate two adoption surfaces beyond the
six core disease-mutation overlays.

| File | Showcased case | What it shows |
|---|---|---|
| `tau_P301L_FTDP-17.png` | Tau 2N4R P301L (FTDP-17) | WT/MT overlay across the full 441-aa 2N4R isoform. The score curves run nearly identical except at the FTDP-17 locus around position 296-302, where two new amyloid hex windows are created upstream of the SVQIVY PHF6 motif. The lower delta-bar panel is silent everywhere except for a sharp green cluster at positions ~296-301. The full-sequence delta is small (+0.007) but the local effect is the diagnostic. |
| `htt_polyQ_ladder.png`   | Huntingtin exon-1 Q21 / Q36 / Q42 | Three stacked panels showing the PMAS hex profile for the canonical Q21, the clinical pathogenic-threshold Q36, and HD-causing Q42 polyQ tract lengths. Yellow shading marks the polyQ region. Orange dots mark every hex window entirely inside the polyQ block; **none** crosses the dashed grey threshold line at 1.686. The polyQ block sits subthreshold across the full pathogenic range — the canonical out-of-domain case for hex-propensity scoring. |

## Reproduction

```bash
# Single canonical amyloid (or all ten via --fasta batch)
python ../tools/visualize.py --fasta canonical_amyloids.fasta \
    --output-dir figures/

# Disease-mutation overlay
python ../tools/visualize.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations E22Q --output figures/abeta42_E22Q_dutch.png \
    --title "Abeta42 wildtype vs E22Q (Dutch HCHWA)"

# Component breakdown
python ../tools/visualize.py KLVFFAEDVGSNKGAII \
    --components --output figures/components_demo.png

# Structural-context showcase
python ../tools/visualize.py \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations A21G --anchor-shading --z-impedance \
    --output figures/abeta42_A21G_flemish_full.png \
    --title "Aβ42 A21G + structural-context overlay"
```

# Tau P301L FTDP-17 overlay
TAU=$(awk '/^>tau_2N4R_human/{p=1; next} /^>/{p=0} p' \
    canonical_amyloids.fasta | tr -d '\n')
python ../tools/visualize.py "$TAU" --mutations P301L \
    --output figures/tau_P301L_FTDP-17.png \
    --title "Tau 2N4R wildtype vs P301L (FTDP-17)"

# Huntingtin polyQ ladder (custom 3-panel layout in
# release/examples/htt_polyQ_ladder.md reproduction block)
```

Or via the Docker container:

```bash
docker run --rm -v "$(pwd)":/work pmas visualize KLVFFAEDVGSNKGAII \
    --output /work/abeta_core.png
docker run --rm -v "$(pwd)":/work pmas visualize \
    DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \
    --mutations A21G --anchor-shading --z-impedance \
    --output /work/abeta_flemish_full.png
```
