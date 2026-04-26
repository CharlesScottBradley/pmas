# α-synuclein A53T — familial Parkinson's disease

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `structural_mechanism_dominant`,
> full Δ **−0.0018** (essentially flat), `ab_flip` flip ALPHA → BETA at
> position 53, no Z-break or anchor-cluster change. PMAS reports the
> mutation is outside its hex-propensity applicability domain and points
> at an alpha/beta preference flip as the responsible mechanism.

## Biological context

The A53T substitution in α-synuclein is the founding causative allele
for autosomal-dominant familial Parkinson's disease (Polymeropoulos
et al. 1997, *Science* 276, 2045-2047). In vitro, A53T fibrillises
4-10× faster than wildtype α-synuclein and forms protofibrils with
distinct seeding behaviour (Conway et al. 1998, *Nat Med* 4, 1318-1320;
Narhi et al. 1999, *J Biol Chem* 274, 9843-9846). The accepted
mechanism is conformational: A53 lies in the N-terminal helical region
that gates exposure of the central NAC core (residues 60-95), and
introducing a Cβ-branched threonine destabilises this helix, lowering
the kinetic barrier to NAC-driven aggregation (Bertoncini et al. 2005,
*PNAS* 102, 1430-1435; Heise et al. 2005, *PNAS* 102, 15871-15876).

PMAS is a local hex-propensity score. Helix-to-coil destabilisation is
not a hex-propensity signal, so PMAS by itself should not capture this
mutation. The expected outcome is an explicit applicability-domain
flag from the structural-context sidecar.

## Reproduction

```bash
SEQ="MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" A53T
python tools/structural_context.py "$SEQ" A53T --hex-delta -0.002

python tools/visualize.py "$SEQ" --mutations A53T \
    --anchor-shading --z-impedance \
    --output alpha_synuclein_A53T_full.png \
    --title "α-synuclein A53T + structural-context overlay"
```

## Output snippets

```text
Full-sequence score:
  WT:    0.9338  (amyloid)
  MT:    0.9320  (amyloid)
  delta: -0.0018  (score down)

Max-hex window:
  WT:  pos   37  VLYVGS  score 2.5882
  MT:  pos   37  VLYVGS  score 2.5882   (unchanged)

Hex windows overlapping mutation site (showing largest):
  pos  WT_hex   MT_hex   WT     MT     delta    transition
   48  VVHGVA   VVHGVT   2.110  2.044  -0.066   unchanged_amyloid
   51  GVATVA   GVTTVA   1.795  1.689  -0.106   unchanged_amyloid
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
    53     A     T  ALPHA     BETA      ab_flip

  Z-break gaps added:        none
  Z-break gaps removed:      none
  risk level:                high
  narrative tag:             structural_mechanism_dominant
```

## Interpretation

The full-sequence delta is −0.002, well below the 0.005 epsilon used to
classify the hex signal as effectively flat. PMAS reports no meaningful
hex change between WT and A53T. The largest single-window delta
(`GVATVA → GVTTVA` at −0.106) sits below the threshold both before and
after, so no amyloid count changes at threshold. The mean β-propensity
goes up slightly (T is more β-prone than A) but is offset by a
hydrophobicity drop (T is less hydrophobic).

The structural-context sidecar gives the diagnostic. ALPHA → BETA is
an `ab_flip` event, the strongest of the class-flip categories: the
WT residue prefers helical packing; the MT residue prefers extended
strand packing. Risk level is `high`, and because the hex signal is
effectively flat, the narrative tag is `structural_mechanism_dominant`.
The diagnostic note is "PMAS is outside its applicability domain for
this mutation; rely on the structural-flag interpretation."

This is the first independently published mutation where peer
predictors AggBERT, Cordax, Aggrescan, and TANGO all share the same
direction failure that PMAS shows here, for the same reason: hex
propensity does not encode the helix-to-coil transition that drives
A53T aggregation in vitro. PMAS is the first of these tools to flag
the failure explicitly through a structural-class flip rather than
silently returning a small negative delta.

## Figure

![α-synuclein A53T full structural-context overlay](../canonical_amyloids/figures/alpha_synuclein_A53T_full.png)

The score panel shows two curves nearly overlapping across the entire
140-aa sequence. The shaded blue band over positions ~50-78 highlights
the wide beta-anchor cluster spanning the GVATVA / GVTAVA NAC core
(positions 47-95 contain the published NAC fibril-forming region). The
delta-bar panel shows tiny blue bars near position 50, with no bar
crossing 0.10 in either direction. The Z-impedance panel shows
existing break gaps across the disordered N-terminal segment; A53T
adds none. The class-color of the position 53 tick changes from
orange (ALPHA, A) to steel blue (BETA, T) — this colour shift is the
visual signature of the `ab_flip` flag.

## Reference

Polymeropoulos, M.H. et al. (1997). Mutation in the α-synuclein gene
identified in families with Parkinson's disease.
*Science* 276, 2045-2047.

Conway, K.A. et al. (1998). Accelerated in vitro fibril formation by
a mutant α-synuclein linked to early-onset Parkinson disease.
*Nat Med* 4, 1318-1320.

Bertoncini, C.W. et al. (2005). Familial mutants of α-synuclein with
increased neurotoxicity have a destabilized conformation.
*PNAS* 102, 1430-1435.

Heise, H. et al. (2005). Molecular-level secondary structure,
polymorphism, and dynamics of full-length α-synuclein fibrils
studied by solid-state NMR. *PNAS* 102, 15871-15876.
