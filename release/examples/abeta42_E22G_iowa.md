# Aβ42 E22G — Iowa HCHWA-IA

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `mixed_mechanisms`, full Δ
> **+0.0168**, no created or rescued amyloid hex windows at threshold,
> max-hex unchanged at `IIGLMV`. The structural-context sidecar fires
> `break_intro` (ALPHA → BREAK at position 22) at `high` risk, so the
> tag combines positive-hex with a structural risk flag.

## Biological context

The E22G substitution in Aβ causes hereditary cerebral haemorrhage
with amyloidosis, Iowa type (HCHWA-IA), an early-onset cerebral
amyloid angiopathy with progressive dementia. The Iowa allele
accelerates Aβ aggregation and increases protofibril stability
in vitro (Grabowski et al. 2001, *Ann Neurol* 49, 697-705; Van
Nostrand et al. 2001, *J Biol Chem* 276, 32860-32866). Unlike the
Dutch (E22Q) and Italian (E22K) substitutions, Iowa introduces a
glycine at the position 22 site, which both removes the charge and
adds a chain-flexibility term that PMAS's structural-context sidecar
catches.

## Reproduction

```bash
SEQ="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" E22G
python tools/structural_context.py "$SEQ" E22G --hex-delta 0.017

python tools/visualize.py "$SEQ" --mutations E22G \
    --output abeta42_E22G_iowa.png \
    --title "Aβ42 wildtype vs E22G (Iowa HCHWA-IA)"
```

## Output snippets

```text
Full-sequence score:
  WT:    1.3200  (amyloid)
  MT:    1.3368  (amyloid)
  delta: +0.0168  (score up)

Hex-window summary:
  total windows: 37   amyloid WT: 14   amyloid MT: 14
  rescued: 0   created: 0

Hex windows overlapping mutation site (showing largest):
  pos  WT_hex   MT_hex   WT     MT     delta    transition
   17  LVFFAE   LVFFAG   2.245  2.560  +0.316   unchanged_amyloid
   18  VFFAED   VFFAGD   1.349  1.591  +0.241   unchanged_not
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
    22     E     G  ALPHA     BREAK     break_intro

  Z-break gaps added:        none
  risk level:                high
  narrative tag:             mixed_mechanisms
```

## Interpretation

PMAS captures the direction. The score lifts by +0.017 driven by the
charge fraction drop in the LVFFAE → LVFFAG window (delta +0.316) and
the adjacent VFFAED → VFFAGD window (+0.241). Neither overlapping window
crosses the hex threshold under the v0.5 calibration, so no new amyloid
windows are created at threshold. The full-sequence delta is smaller
than Dutch (+0.041) because glycine carries a v0.4 interior-G penalty
(`w_G = 0.30`) that partially offsets the gain from removing the
charge.

The structural-context sidecar adds an important second signal: the
ALPHA → BREAK flip at position 22 is a `break_intro` event, which
raises the risk level to `high`. The mutation's published in vitro
acceleration (Grabowski 2001; Van Nostrand 2001) is therefore consistent
with two mechanisms: a hex-propensity lift that PMAS sees, and a
chain-break introduction that PMAS does not directly score but the
sidecar flags. The composite narrative tag `mixed_mechanisms` is the
honest summary: PMAS captures part of the effect, and there is
additional structural risk that the user should not ignore. This is the
canonical example of when both panels of the PMAS interface matter
together.

## Figure

![Aβ42 E22G (Iowa) WT/MT overlay](../canonical_amyloids/figures/abeta42_E22G_iowa.png)

Compare against `abeta42_E22Q_dutch.png` (Dutch) for the contrast: the
Dutch overlay shows two created amyloid windows (peaks crossing the
threshold line), while the Iowa overlay shows the same direction but
neither overlapping window crosses the threshold. The class-color of
the position 22 tick is purple in MT (BREAK) compared to orange in WT
(ALPHA, charged) — this colour shift is the visual signature of the
`break_intro` flip.

## Reference

Grabowski, T.J. et al. (2001). Novel amyloid precursor protein mutation
in an Iowa family with dementia and severe cerebral amyloid angiopathy.
*Ann Neurol* 49, 697-705.

Van Nostrand, W.E. et al. (2001). Pathogenic effects of D23N Iowa
mutant amyloid β-protein. *J Biol Chem* 276, 32860-32866.
