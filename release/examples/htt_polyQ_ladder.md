# Huntingtin polyQ ladder — explicit applicability boundary (Q21 / Q36 / Q42)

[← back to index](README.md)

> **Verdict (PMAS v0.5):** all three polyQ variants score
> **subthreshold** at every hex window inside the polyQ block. Q21
> (canonical) score 0.42, Q36 (clinical pathogenic threshold) 0.49, Q42
> (HD-causing) 0.51 — none crosses the full-sequence 0.6 threshold and
> none of the polyQ-internal hex windows crosses the 1.686 hex
> threshold. The pure `QQQQQQ` hex scores **0.82**, less than half
> the threshold. PMAS reports the explicit applicability boundary by
> a flat null result; no mutation is needed to surface this.

## Biological context

Huntington's disease is caused by an expansion of the CAG-repeat tract
in HTT exon 1, which translates to an expanded polyglutamine (polyQ)
run at the N-terminus of the huntingtin protein. The reference Q21
allele is non-pathogenic. Q36 is the lower clinical threshold for
penetrant disease in heterozygotes; Q42 is unambiguously pathogenic
and produces classical HD with juvenile onset
(Andrew et al. 1993, *Nat Genet* 4, 398-403; Walker 2007,
*Lancet* 369, 218-228). The aggregation behaviour of polyQ peptides is
length-dependent: above ~Q35-Q40, polyQ tracts aggregate into β-sheet
amyloid in vitro and form intracellular inclusions in vivo
(Scherzinger et al. 1999, *PNAS* 96, 4604-4609; Chen et al. 2002,
*Biochemistry* 41, 7391-7399).

The aggregation mechanism for polyQ amyloid is conformational and
side-chain-mediated rather than backbone-hex-mediated: glutamines stack
into a β-sheet via amide-amide hydrogen bonds between Q side chains,
not via the canonical hydrophobic / Cβ-branched / aromatic strand-
forming residues that make up the PMAS hex-propensity surface. PMAS's
4-feature score (mean β-propensity, mean hydrophobicity, fraction
charged, interior G/P) does not encode this side-chain amide-stacking
mechanism, and the score therefore stays subthreshold across the
pathogenic polyQ range. This is the canonical out-of-domain case for
hex-propensity scorers; AggBERT, Cordax, Aggrescan, and TANGO share
the same boundary (Pawar et al. 2005, *J Mol Biol* 350, 379-392 —
generic hex predictors miss polyQ unless explicitly trained on it).

## Reproduction

```bash
# Build a synthetic FASTA with three polyQ tract lengths in HTT exon 1.
PRE="MATLEKLMKAFESLKSF"
POST="PPPPPPPPPPPQLPQPPPQAQPLLPQPQPPPPPPPPPPGPAVAEEPLHRPKK"
{
  printf ">htt_Q21_canonical\n%s%s%s\n" "$PRE" "$(printf 'Q%.0s' {1..21})" "$POST"
  printf ">htt_Q36_threshold\n%s%s%s\n" "$PRE" "$(printf 'Q%.0s' {1..36})" "$POST"
  printf ">htt_Q42_pathogenic\n%s%s%s\n" "$PRE" "$(printf 'Q%.0s' {1..42})" "$POST"
} > htt_polyQ_ladder.fasta

# Score each variant
python tools/score_engine.py --fasta htt_polyQ_ladder.fasta
python tools/proteome_scorer.py --mode proteome \
    --input htt_polyQ_ladder.fasta --output htt_scores.csv

# Score the pure Q-block hex window directly
python tools/score_engine.py --sequence QQQQQQ

# Render the comparative profile (3 stacked panels)
# (canonical figure shipped at
#  release/canonical_amyloids/figures/htt_polyQ_ladder.png)
python tools/visualize.py --fasta htt_polyQ_ladder.fasta \
    --output-dir htt_plots/
```

## Output snippets

```text
# QQQQQQ hex window (all-Q hexamer)
score: 0.8167  decision: not_amyloid  threshold: 1.686

# Full-sequence summaries
htt_Q21_canonical (90 aa):    score 0.4190  not_amyloid
htt_Q36_threshold (105 aa):   score 0.4858  not_amyloid
htt_Q42_pathogenic (111 aa):  score 0.5074  not_amyloid

# Per-variant amyloid hex window count inside the polyQ tract:
Q21: 0 of 16 polyQ-internal windows above threshold
Q36: 0 of 31 polyQ-internal windows above threshold
Q42: 0 of 37 polyQ-internal windows above threshold
```

## Interpretation

The full-sequence score increases monotonically with polyQ length —
0.42 → 0.49 → 0.51 across Q21 → Q36 → Q42 — but the increase is the
arithmetic consequence of averaging over a sequence with a longer
QQQQQQ baseline (Q's β-propensity 1.04 and hydrophobicity 4.3 sit
above the average for the polyproline-rich C-terminal tail). It is
not a transition through a threshold. None of the three variants
crosses the 0.6 full-sequence threshold or the 1.686 hex threshold at
any window inside the polyQ tract. The pure `QQQQQQ` hex window scores
0.82 directly — less than half the threshold — which is the underlying
fact that drives the null result regardless of how long the Q-tract is.

This is the **explicit applicability boundary** for PMAS v0.5 on polyQ
diseases. The score function is honest about not being able to model
side-chain-mediated aggregation. The companion stub `kinetics_v1` (M9)
in `release/parameters.yml` is the future scoring path that would close
this gap by adding amide-hbond-capacity and backbone-register-lock
fields. PMAS v0.5 itself does not, and this walkthrough exists so that
users hitting a polyQ workload immediately see the boundary rather
than running the score and trusting the subthreshold output.

## Figure

![Huntingtin exon-1 polyQ ladder](../canonical_amyloids/figures/htt_polyQ_ladder.png)

Three stacked panels show Q21 (top, slate), Q36 (middle, purple), and
Q42 (bottom, crimson). The yellow shaded band marks the polyQ tract in
each variant. Orange dots inside the band mark every hex window that
sits entirely within the polyQ block; **none** of these markers
crosses the dashed grey threshold line at 1.686. The N-terminal LKSF
region of HTT exon 1 produces the only above-baseline peak in any
panel (around position 14, score ~1.47), and even that peak does not
cross the threshold. The C-terminal proline-rich segment is uniformly
near zero. The figure is the headline visual for the applicability-
boundary documentation.

## Reference

Andrew, S.E. et al. (1993). The relationship between trinucleotide
(CAG) repeat length and clinical features of Huntington's disease.
*Nat Genet* 4, 398-403.

Walker, F.O. (2007). Huntington's disease.
*Lancet* 369, 218-228.

Scherzinger, E. et al. (1999). Self-assembly of polyglutamine-
containing huntingtin fragments into amyloid-like fibrils:
implications for Huntington's disease pathology.
*PNAS* 96, 4604-4609.

Chen, S. et al. (2002). Huntington's disease age-of-onset linked to
polyglutamine aggregation nucleation.
*Biochemistry* 41, 7391-7399.

Pawar, A.P. et al. (2005). Prediction of "aggregation-prone" and
"aggregation-susceptible" regions in proteins associated with
neurodegenerative diseases.
*J Mol Biol* 350, 379-392.
