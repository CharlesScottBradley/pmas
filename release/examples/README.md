# PMAS — Worked examples gallery

Walkthroughs that exercise the full PMAS toolchain end-to-end on ten
canonical aggregation cases. Each example uses one or more of the five
CLI entry points in tandem:

1. `tools/score_engine.py` — single sequence score and components.
2. `tools/mutation_scorer.py` — wildtype vs mutant comparison.
3. `tools/structural_context.py` — Chou-Fasman / Hovmöller sidecar
   (per-residue class, Z-impedance breaks, β-anchor clusters,
   class-flip narrative tag).
4. `tools/visualize.py` — per-residue PMAS profile plot, optionally
   overlaid with the structural-context sidecar.
5. `tools/coaggregation_scorer.py` — two-sequence cross-seeding
   compatibility scorer (chemistry + class match between amyloid
   hex hotspots; solvent accessibility not modelled).

The cases were chosen to span the full applicability surface of
PMAS v0.5: positive single-sequence captures, partial captures with
structural assist, explicit out-of-domain single-sequence failures,
and a positive plus boundary case for two-sequence co-aggregation.

### Single-sequence and single-mutation walkthroughs

| Case                                       | Disease               | Mutation | Δ full      | Narrative tag                         | PMAS verdict                |
|--------------------------------------------|-----------------------|----------|------------:|---------------------------------------|-----------------------------|
| [Aβ42 E22Q](abeta42_E22Q_dutch.md)         | HCHWA-Dutch           | E22Q     |  +0.0409   | hex_propensity_mild_softening         | clean capture, 2 created hex|
| [Aβ42 E22G](abeta42_E22G_iowa.md)          | HCHWA-IA-Iowa         | E22G     |  +0.0168   | mixed_mechanisms                      | capture + structural assist |
| [Aβ42 E22K](abeta42_E22K_italian.md)       | AD with vasculopathy  | E22K     |  +0.0107   | hex_propensity_dominant               | clean capture (negative ctrl)|
| [Tau P301L](tau_P301L.md)                  | FTDP-17 tauopathy     | P301L    |  +0.0072   | hex_propensity_mild_softening         | local capture, 2 created hex|
| [α-syn A53T](alpha_synuclein_A53T.md)      | familial PD           | A53T     |  −0.0018   | structural_mechanism_dominant         | out-of-domain (PMAS flags)  |
| [IAPP S20G](iapp_S20G.md)                  | early-onset T2D       | S20G     |  −0.0227   | structural_mechanism_dominant         | out-of-domain (PMAS flags)  |
| [Aβ42 A21G](abeta42_A21G_flemish.md)       | AD with vasculopathy  | A21G     |  −0.0250   | structural_mechanism_dominant         | out-of-domain (PMAS flags)  |
| [HTT polyQ ladder](htt_polyQ_ladder.md)    | Huntington's disease  | Q21/36/42| (subthr.)  | (no mutation; explicit boundary)      | out-of-domain (subthreshold)|

### Two-sequence co-aggregation walkthroughs

| Case                                                                         | Pair                              | Max sim | Compat pairs | Narrative tag             | PMAS verdict                                |
|------------------------------------------------------------------------------|-----------------------------------|--------:|-------------:|---------------------------|---------------------------------------------|
| [Aβ + α-synuclein](abeta_synuclein_coaggregation.md)                          | LBV-AD / DLB cross-seeders        | 0.864   | 5            | cross_seeding_compatible  | positive capture (NAC core matches Aβ Cterm)|
| [Aβ + lysozyme](abeta_lysozyme_coaggregation.md)                              | folded-core applicability boundary| 0.748   | 0            | mixed_compatibility       | boundary case (chemistry positive but no in-vivo cross-seed; native-fold protection not modelled) |

## How to read the gallery

### Single-sequence and single-mutation walkthroughs

The first four rows are **PMAS captures**. The Dutch case is the
cleanest: a sub-threshold-to-amyloid transition at two hex windows
plus a max-hex shift to the mutated central core. Iowa and Italian are
charge-modulating substitutions where PMAS captures the direction
correctly with smaller magnitude. Tau P301L is a local capture: the
full-sequence delta is small (+0.007), but the local effect creates
two new amyloid hex windows immediately upstream of the SVQIVY PHF6
nucleation motif. The Italian case is the negative control for the
structural sidecar — a charge-charge swap with no class flip, which
correctly classifies as `hex_propensity_dominant`.

The next three rows are **honest applicability-boundary cases**. α-syn
A53T's biology is helix destabilisation; IAPP S20G's is conformational
flexibility around the GSGNH segment; Aβ A21G's is upstream APP
γ-secretase processing. None of these mechanisms is a hex-propensity
signal at the affected residue, and PMAS's hex score does not capture
any of them. The structural-context sidecar fires the diagnostic class
flip — `ab_flip` for A53T, `break_intro` for S20G and A21G — and the
narrative tag `structural_mechanism_dominant` tells the user that
PMAS is outside its applicability domain. AggBERT, Cordax, Aggrescan,
and TANGO share the same direction failures on these mutations, but
none of them flag the out-of-domain status explicitly. PMAS v0.5
does, and this is the gallery's central interpretive contribution.

### Two-sequence co-aggregation walkthroughs

The eighth row is the **HTT polyQ ladder**: Q21 (canonical), Q36
(clinical pathogenic threshold), Q42 (HD-causing). All three score
subthreshold across the full sequence and at every hex window inside
the polyQ tract. The pure `QQQQQQ` hex scores 0.82, less than half the
1.686 threshold, regardless of repeat-tract length. This is the
canonical out-of-domain class for hex-propensity scorers; it is in the
gallery as a single mutation-free walkthrough so that users hitting a
polyQ workload immediately see the boundary.

The two **co-aggregation walkthroughs** demonstrate the v1 two-sequence
scorer. **Aβ + α-synuclein** is the positive case: max pair similarity
0.864 between the Aβ C-terminal IIGLMV / VGGVVI cluster and the α-syn
NAC-region GVATVA / GVTAVA / VVTGVT motifs, five compatible pairs above
the 0.75 threshold, narrative tag `cross_seeding_compatible`. Both
proteins are intrinsically disordered monomers whose hex hotspots are
solvent-accessible — the property that makes the chemistry-level
compatibility score predictive in vivo. **Aβ + lysozyme** is the
applicability-boundary case: lysozyme's hydrophobic core registers as
24 hex hotspots above threshold, but the in-vivo behaviour is
native-fold protection, not amyloid templating. The narrative tag
`mixed_compatibility` (max pair similarity 0.748, zero compatible pairs
above the 0.75 threshold) sits clearly below the cross-seeding band,
but the load-bearing disclosure is the diagnostic note: PMAS does not
model solvent accessibility, native-fold protection, or disorder
propensity. Users must combine the score with disorder predictors and
structural data for globular-protein workloads.

## Reproduction

Every example is reproducible from the published v0.5 parameter table
(`release/parameters.yml`) with no external state. The exact CLI
commands appear in each walkthrough's "Reproduction" block. Output
snippets in the walkthroughs are verbatim from
`tools/mutation_scorer.py` and `tools/structural_context.py` against
the sequences quoted in each file.

```bash
# Run any single-sequence walkthrough end-to-end (Aβ42 E22Q Dutch shown):
SEQ="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"

python tools/score_engine.py --sequence "$SEQ"
python tools/mutation_scorer.py "$SEQ" E22Q
python tools/structural_context.py "$SEQ" E22Q --hex-delta 0.041
python tools/visualize.py "$SEQ" --mutations E22Q \
    --output abeta42_E22Q_dutch.png

# Run a two-sequence co-aggregation walkthrough (Aβ42 + α-synuclein):
SYN=$(awk '/^>alpha_synuclein/{p=1; next} /^>/{p=0} p' \
    canonical_amyloids/canonical_amyloids.fasta | tr -d '\n')
python tools/coaggregation_scorer.py "$SEQ" "$SYN" \
    --label-a abeta42 --label-b alpha_synuclein
```

Or via the Docker container:

```bash
docker run --rm pmas:0.4 score --sequence "$SEQ"
docker run --rm pmas:0.4 mutate "$SEQ" E22Q
docker run --rm pmas:0.4 structural-context "$SEQ" E22Q --hex-delta 0.041
docker run --rm -v "$(pwd)":/work pmas:0.4 visualize "$SEQ" \
    --mutations E22Q --output /work/abeta42_E22Q_dutch.png
docker run --rm pmas:0.4 coaggregate "$SEQ" "$SYN"
```

## Citation

PMAS bioRxiv preprint pending. Reference list per walkthrough follows
the original literature describing each disease mutation and the
parameter-derivation citations in
`tools/structural_context.py` (Chou & Fasman 1974, Hovmöller et al.
2002, Pauling & Corey 1951, Eisenberg et al. 1984).
