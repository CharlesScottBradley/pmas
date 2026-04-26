# Aβ42 + α-synuclein — co-aggregation compatibility

[← back to index](README.md)

> **Verdict (PMAS v0.5):** narrative tag `cross_seeding_compatible`,
> max pair similarity **0.864** (`VGGVVI` ↔ `VGGAVV`), **5 compatible
> hex pairs** above the 0.75 compat threshold, asymmetric scores
> A→B 0.72 / B→A 0.73 (near-symmetric templating). The matched hex
> windows correspond to the Aβ C-terminal IIGLMV/VGGVVI cluster and
> the α-synuclein NAC-region GVATVA / GVTAVA / VVTGVT motifs — the
> two regions that solid-state NMR pinpoints as the core β-sheet
> interfaces in their respective fibrils.

## Biological context

Co-aggregation between Aβ and α-synuclein is one of the most
extensively documented protein cross-seeding interactions. Both
proteins are deposited in Lewy-body variant Alzheimer's disease
(LBV-AD) and dementia with Lewy bodies (DLB), and double-transgenic
mouse models accelerate both Aβ plaque burden and α-synuclein
inclusion formation relative to single-transgene controls (Masliah
et al. 2001, *PNAS* 98, 12245-12250). In vitro, Aβ accelerates
α-synuclein fibrillation and α-synuclein modulates Aβ aggregation
kinetics (Mandal et al. 2006, *Neurochem Res* 31, 1153-1162;
Köppen et al. 2020, *Molecules* 25, 580).

The structural basis of cross-seeding is shared chemistry in the
β-strand-forming cores. Aβ's central LVFFA core (positions 17-21)
plus its C-terminal IIGLMV / VGGVVI cluster (positions 31-37) and
α-synuclein's NAC region (positions 60-95, dominated by GVATVA /
GVTAVA / VVTGVT) both consist of Cβ-branched aliphatic and aromatic
residues with low charge density — exactly the chemistry profile
that nucleates a parallel-in-register cross-β fibril.

## Reproduction

```bash
ABETA="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
SYN=$(awk '/^>alpha_synuclein/{p=1; next} /^>/{p=0} p' \
    release/canonical_amyloids/canonical_amyloids.fasta | tr -d '\n')

# The canonical co-aggregation comparison
python tools/coaggregation_scorer.py "$ABETA" "$SYN" \
    --label-a abeta42 --label-b alpha_synuclein

# JSON output for downstream consumption
python tools/coaggregation_scorer.py "$ABETA" "$SYN" \
    --label-a abeta42 --label-b alpha_synuclein --json

# FASTA-pair input alternative
{
  printf ">abeta42\n%s\n" "$ABETA"
  printf ">alpha_synuclein\n%s\n" "$SYN"
} > pair.fasta
python tools/coaggregation_scorer.py --fasta-pair pair.fasta
```

## Output snippets

```text
Hotspot counts (hex windows >= hex threshold):
  A: 14
  B: 17

Pair similarity aggregates:
  total pairs:               238
  compatible pairs:          5
  max similarity:            0.8641
  mean top-10 similarity:    0.7607
  asymmetric A->B:           0.7228  (A as template, B as substrate)
  asymmetric B->A:           0.7348  (B as template, A as substrate)

Top compatible pairs (by similarity):
  A_pos  A_hex   B_pos  B_hex      sim   class    chem      id  compat
     36  VGGVVI     66  VGGAVV   0.864   0.833   0.952   0.667  YES
     34  LMVGGV     69  AVVTGV   0.762   0.667   0.946   0.500  YES
     35  MVGGVV     70  VVTGVT   0.757   0.667   0.935   0.500  YES
     37  GGVVIA     67  GGAVVT   0.757   0.667   0.933   0.500  YES
     37  GGVVIA     68  GAVVTG   0.757   0.667   0.933   0.500  YES

Narrative tag:   cross_seeding_compatible
```

## Interpretation

The headline pair is **Aβ VGGVVI (positions 36-41) ↔ α-syn VGGAVV
(positions 66-71)** at similarity 0.864. The two hex windows agree
on Chou-Fasman class at 5 of 6 positions (V/V, G/G, G/G, V/A, V/V,
I/V) and share four residues outright (V, G, G, V). The chemistry
similarity is 0.95 — both windows have nearly identical 4-feature
component vectors (high β-propensity, high hydrophobicity, zero
charge, zero G/P interior). This is the canonical signature of a
parallel-in-register cross-β strand interface.

The next four compatible pairs all involve the same regions: Aβ's
LMVGGV / MVGGVV / GGVVIA windows (positions 34-39) match α-syn's
AVVTGV / VVTGVT / GGAVVT / GAVVTG windows (positions 67-71). These
correspond to the two best-characterised fibril cores in the
literature: Aβ42 residues 31-42 (which contributes the C-terminal
β-sheet of the cross-β fibril) and α-syn residues 60-77 (the
canonical NAC-region β-strands that solid-state NMR identifies as
the fibril spine).

The asymmetric scores are nearly equal (A→B 0.72, B→A 0.73), which
matches the in vitro observation that cross-seeding works in both
directions: Aβ seeds α-syn aggregation, and α-syn seeds Aβ
aggregation, with broadly comparable kinetic enhancement (Mandal
et al. 2006; Köppen et al. 2020).

The narrative tag `cross_seeding_compatible` indicates that the
chemistry and class match between hex hotspots is high enough to
support cross-templating. The diagnostic note retains the v1
applicability caveat: PMAS does not model solvent accessibility,
native-fold protection, or disorder propensity. For both Aβ and
α-synuclein this is irrelevant because both are intrinsically
disordered monomers whose hex hotspots are accessible to solvent
in their unfolded state — the very property that makes them
amyloidogenic in vivo. For globular proteins the same compatibility
score does not imply cross-seeding; see the
[`abeta_lysozyme_coaggregation.md`](abeta_lysozyme_coaggregation.md)
walkthrough (the applicability-boundary case) for the contrast.

## Reference

Masliah, E. et al. (2001). β-amyloid peptides enhance α-synuclein
accumulation and neuronal deficits in a transgenic mouse model
linking Alzheimer's disease and Parkinson's disease.
*PNAS* 98, 12245-12250.

Mandal, P.K. et al. (2006). Interaction between Aβ peptide and
α-synuclein: molecular mechanisms in overlapping pathology of
Alzheimer's and Parkinson's in dementia with Lewy body disease.
*Neurochem Res* 31, 1153-1162.

Köppen, J. et al. (2020). Amyloid-β peptides trigger aggregation
of α-synuclein in vitro. *Molecules* 25, 580.

Giasson, B.I. et al. (2003). Initiation and synergistic
fibrillization of tau and α-synuclein.
*Science* 300, 636-640.
