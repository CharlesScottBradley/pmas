# Aβ42 E22K — Italian (Tottori-like) AD with vasculopathy

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `hex_propensity_dominant`,
> full Δ **+0.0107**, no class flip (ALPHA → ALPHA, charged-charged
> swap), risk level `low`. The negative-control demonstration:
> a positive PMAS signal with no structural-mechanism flag.

## Biological context

The E22K substitution at the same position 22 causes Italian-type
familial Alzheimer's disease with cerebral amyloid angiopathy
(Bugiani et al. 2010, *Arch Neurol* 67, 987-995;
Miravalle et al. 2000, *J Biol Chem* 275, 27110-27116). The mutation
swaps a negatively charged glutamate (E) for a positively charged
lysine (K) — both ALPHA-class residues under the canonical
Chou-Fasman taxonomy. The published phenotype is more like classical
AD than the Dutch presentation, with predominantly parenchymal plaques
plus cerebrovascular involvement.

This case is the negative control for the structural-context sidecar:
two charged residues swapping should **not** trigger a class flip, so
the narrative tag should fall in the `hex_propensity_dominant` band.

## Reproduction

```bash
SEQ="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" E22K
python tools/structural_context.py "$SEQ" E22K --hex-delta 0.011

python tools/visualize.py "$SEQ" --mutations E22K \
    --output abeta42_E22K_italian.png \
    --title "Aβ42 wildtype vs E22K (Italian AD-CAA)"
```

## Output snippets

```text
Full-sequence score:
  WT:    1.3200  (amyloid)
  MT:    1.3307  (amyloid)
  delta: +0.0107  (score up)

Hex-window summary:
  total windows: 37   amyloid WT: 14   amyloid MT: 14
  rescued: 0   created: 0

Hex windows overlapping mutation site (showing largest):
  pos  WT_hex   MT_hex   WT     MT     delta    transition
   17  LVFFAE   LVFFAK   2.245  2.348  +0.104   unchanged_amyloid
   18  VFFAED   VFFAKD   1.349  1.421  +0.072   unchanged_not
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
    22     E     K  ALPHA     ALPHA     none

  Z-break gaps added:        none
  Z-break gaps removed:      none
  anchor-cluster gained:     none
  anchor-cluster lost:       none
  risk level:                low
  narrative tag:             hex_propensity_dominant
```

## Interpretation

The full-sequence delta is the smallest of the three Aβ position-22
substitutions: +0.011, against +0.041 (Dutch) and +0.017 (Iowa). PMAS
correctly classifies the substitution as a charge swap with a small
positive hex effect. The largest single-window delta lands on `LVFFAE
→ LVFFAK` at +0.104; this is half the magnitude of the corresponding
Dutch shift because both E and K count as charged in the
`f_charged` term, so the (1 − f_charged) factor is unchanged. The
remaining +0.011 sequence-level delta comes from the small β-propensity
and hydrophobicity differences between K and E.

The structural-context sidecar correctly reports no class flip
(ALPHA → ALPHA), no Z-break addition, no anchor-cluster change. The
risk level is `low` and the narrative tag is `hex_propensity_dominant`.
This is the cleanest example of a "PMAS owns this one" mutation — the
hex-propensity surface captures the effect, and there is no
out-of-domain signal that the user needs to be warned about.

By contrast, Aβ Dutch (E22Q) gives `hex_propensity_mild_softening` (a
medium-risk class flip alongside positive hex) and Aβ Iowa (E22G) gives
`mixed_mechanisms` (high-risk break_intro alongside positive hex). The
three position-22 mutations span three different narrative tags despite
all three increasing the PMAS score — the structural-context sidecar
disambiguates them.

## Figure

![Aβ42 E22K (Italian) WT/MT overlay](../canonical_amyloids/figures/abeta42_E22K_italian.png)

The MT (crimson) curve sits very slightly above the WT (slate) curve in
the central LVFFA region, with green delta bars in the lower panel
clustered at the +0.05 to +0.10 range. None of the green bars is large
enough to flip a window from below threshold to above. The mutation
position tick is bolded red, and the residue letter is K with no class
colour change relative to the WT (E and K share the ALPHA orange).

## Reference

Bugiani, O. et al. (2010). Hereditary cerebral hemorrhage with
amyloidosis associated with the E693K mutation of APP.
*Arch Neurol* 67, 987-995.

Miravalle, L. et al. (2000). Substitutions at codon 22 of Alzheimer's
Aβ peptide induce diverse conformational changes and apoptotic
effects in human cerebral endothelial cells. *J Biol Chem* 275,
27110-27116.
