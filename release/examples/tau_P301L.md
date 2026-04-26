# Tau P301L — frontotemporal dementia with parkinsonism (FTDP-17)

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `hex_propensity_mild_softening`,
> full Δ **+0.0072**, **2 created** amyloid hex windows
> (`NIKHVP → NIKHVL`, `IKHVPG → IKHVLG`) just upstream of the SVQIVY
> PHF6 nucleation motif, `break_remove` flip BREAK → ALPHA at position
> 301, Z-break gap removed at position 301. PMAS captures the
> direction with an auxiliary structural-softening flag.

## Biological context

The P301L mutation in MAPT (microtubule-associated protein tau) causes
frontotemporal dementia with parkinsonism linked to chromosome 17
(FTDP-17), a neurodegenerative tauopathy with frontotemporal lobar
degeneration and intracellular tau-positive inclusions
(Hutton et al. 1998, *Nature* 393, 702-705;
Spillantini et al. 1998, *PNAS* 95, 7737-7741). In vitro, P301L
accelerates tau aggregation and seeds paired-helical-filament
formation more efficiently than wildtype 2N4R tau
(Nacharaju et al. 1999, *FEBS Lett* 447, 195-199;
Combs and Gamblin 2012, *Biochemistry* 51, 8597-8607). The accepted
mechanism combines (a) loss of the proline-imposed local rigidity
that disfavours β-strand packing in the PGGGS connecting segment, and
(b) faster nucleation by the adjacent VQIVYK PHF6 hexapeptide motif
(positions 306-311 in 2N4R numbering).

The P301L position sits in a `KHVPGGGSVQIVYK` segment whose
proline-glycine richness is what distinguishes the wildtype linker
from a strand-competent stretch. Removing that proline is the kind of
local-chemistry change that PMAS's hex-propensity surface can see.

## Reproduction

```bash
# 2N4R tau full-length sequence (441 aa). Position 301 is the first
# residue of the PGGGS spacer immediately upstream of the VQIVYK
# PHF6 motif (positions 306-311).
SEQ_FILE=release/canonical_amyloids/canonical_amyloids.fasta
SEQ=$(awk '/^>tau_2N4R_human/{p=1; next} /^>/{p=0} p' "$SEQ_FILE" | tr -d '\n')

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" P301L
python tools/structural_context.py "$SEQ" P301L --hex-delta 0.007

python tools/visualize.py "$SEQ" --mutations P301L \
    --output tau_P301L_FTDP-17.png \
    --title "Tau 2N4R wildtype vs P301L (FTDP-17)"
```

## Output snippets

```text
Full-sequence score:
  WT:    0.7164  (amyloid)
  MT:    0.7235  (amyloid)
  delta: +0.0072  (score up)

Max-hex window:
  WT:  pos  305  SVQIVY  score 2.8636
  MT:  pos  305  SVQIVY  score 2.8636   (unchanged — PHF6 motif intact)

Hex-window summary:
  total windows: 436   amyloid WT: 21   amyloid MT: 23
  rescued: 0   created: 2

Hex windows overlapping mutation site (showing largest):
  pos   WT_hex   MT_hex   WT     MT     delta    transition
   296  NIKHVP   NIKHVL   1.437  2.059  +0.622   created
   297  IKHVPG   IKHVLG   1.408  2.022  +0.615   created
   298  KHVPGG   KHVLGG   0.374  1.447  +1.073   unchanged_not
   299  HVPGGG   HVLGGG   0.240  1.305  +1.065   unchanged_not
```

```text
Mutation structural diff:
   pos    WT    MT  WT class  MT class  flip_kind
   301     P     L  BREAK     ALPHA     break_remove

  Z-break gaps added:        none
  Z-break gaps removed:      [301]
  risk level:                medium
  narrative tag:             hex_propensity_mild_softening
```

## Interpretation

PMAS captures the direction. The full-sequence delta is small (+0.007)
because the change affects only six overlapping hex windows out of 436
total — a 1.4% slice — but the **local effect is strong**. Removing
the proline at position 301 unfreezes the upstream `NIKHV-P` and
`IKHV-PG` segments from their proline-imposed break, and both windows
cross the 1.686 hex threshold for the first time (deltas +0.62 and
+0.62, transition `created` for both). The downstream PHF6 max-hex
window (`SVQIVY` at position 305) is unchanged in both score and
position because it does not overlap the mutation. The net result: two
new amyloid hex windows nucleating immediately upstream of an already-
strong PHF6 motif, which is the structural picture that the in vitro
acceleration data implies.

The structural-context sidecar adds a corroborating signal. BREAK →
ALPHA is a `break_remove` event, classified as medium risk. The
Z-impedance scan reports a removed break gap at the 301-302 boundary
because P (Z=13.77) drops to L (Z=10.37), narrowing the |Γ|² ratio
below the 0.20 cutoff. The narrative tag
`hex_propensity_mild_softening` combines the positive hex shift with
the medium-risk class flip; this is the same band as the Aβ Dutch
(E22Q) case, but with the structural component pointing in the
opposite direction (Dutch added a CAP softening, P301L removed a BREAK
rigidity).

This case demonstrates that PMAS is **not** symmetric on chain-break
mutations: introducing a break against an amyloid-prone window
(Flemish, S20G) gives a wrong-direction false negative; removing a
break that was suppressing an amyloid-prone window (P301L) gives a
correct-direction true positive that locally creates new amyloid hex
windows. Both behaviours are visible through the structural sidecar
and the per-window delta table.

## Figure

![Tau 2N4R WT vs P301L (FTDP-17)](../canonical_amyloids/figures/tau_P301L_FTDP-17.png)

The 441-aa overview shows WT (slate) and MT (crimson) curves running
nearly identical across the full sequence except at the FTDP-17
locus. The lower delta-bar panel is silent everywhere except for a
green cluster of bars at position ~296-301, the only region in the
sequence where the mutation lifts hex windows above threshold.

## Reference

Hutton, M. et al. (1998). Association of missense and 5'-splice-site
mutations in tau with the inherited dementia FTDP-17.
*Nature* 393, 702-705.

Spillantini, M.G. et al. (1998). Mutation in the tau gene in familial
multiple system tauopathy with presenile dementia.
*PNAS* 95, 7737-7741.

Nacharaju, P. et al. (1999). Accelerated filament formation from tau
protein with specific FTDP-17 missense mutations.
*FEBS Lett* 447, 195-199.

Combs, B. and Gamblin, T.C. (2012). FTDP-17 tau mutations induce
distinct effects on aggregation and microtubule interactions.
*Biochemistry* 51, 8597-8607.
