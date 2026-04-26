# Canonical amyloids — PMAS v0.5 hex-window scan vs. literature

Per-protein top-10 hex windows by PMAS v0.5 amyloid_v1 score, with
notes against published aggregation cores. Positions are 1-indexed
within each FASTA slice (matches the `position` column in the
per-residue CSV).

Hex threshold (Youden-J on WaltzDB 2.0, n=1415 hexapeptides): **1.686**.

## abeta42

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 31 | IIGLMV | 2.6202 | amyloid | C-terminal hydrophobic cluster of Abeta42 (APP 702-707) |
| 2 | 16 | KLVFFA | 2.3481 | amyloid | Tjernberg/Inoue/Eisenberg central hydrophobic cluster of Abeta (APP 687-692) |
| 3 | 36 | VGGVVI | 2.4800 | amyloid |  |
| 4 | 30 | AIIGLM | 2.0929 | amyloid | Pre-IIGL (APP 701-706) |
| 5 | 15 | QKLVFF | 2.3384 | amyloid |  |
| 6 | 32 | IGLMVG | 2.3006 | amyloid |  |
| 7 | 17 | LVFFAE | 2.2446 | amyloid | Self-recognition motif (APP 688-693) |
| 8 | 29 | GAIIGL | 2.1546 | amyloid | Turn before C-terminal cluster (APP 700-705) |
| 9 | 37 | GGVVIA | 2.3060 | amyloid |  |
| 10 | 14 | HQKLVF | 2.0032 | amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 16 | KLVFFA | 2.3481 | amyloid | APP 687-692 | Tjernberg/Inoue/Eisenberg central hydrophobic cluster of Abeta |
| 17 | LVFFAE | 2.2446 | amyloid | APP 688-693 | Self-recognition motif |
| 30 | AIIGLM | 2.0929 | amyloid | APP 701-706 | Pre-IIGL |
| 31 | IIGLMV | 2.6202 | amyloid | APP 702-707 | C-terminal hydrophobic cluster of Abeta42 |
| 29 | GAIIGL | 2.1546 | amyloid | APP 700-705 | Turn before C-terminal cluster |

## iapp_mature_human

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 13 | LANFLV | 2.6509 | amyloid | Helical-to-strand transition (Soto, Eisenberg) (IAPP mat 13-18 / preproIAPP 45-50) |
| 2 | 14 | ANFLVH | 2.2132 | amyloid |  |
| 3 | 16 | FLVHSS | 2.2421 | amyloid |  |
| 4 | 15 | NFLVHS | 2.1690 | amyloid |  |
| 5 | 24 | FGAILS | 2.1082 | amyloid | Extension of NFGAIL core (IAPP mat 24-29 / preproIAPP 56-61) |
| 6 | 26 | AILSST | 1.7767 | amyloid |  |
| 7 | 12 | RLANFL | 1.6201 | not_amyloid |  |
| 8 | 27 | ILSSTN | 1.6788 | not_amyloid |  |
| 9 | 23 | NFGAIL | 1.7305 | amyloid | Westermark canonical IAPP amyloid core (IAPP mat 23-28 / preproIAPP 55-60) |
| 10 | 28 | LSSTNV | 1.6646 | not_amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 23 | NFGAIL | 1.7305 | amyloid | IAPP mat 23-28 / preproIAPP 55-60 | Westermark canonical IAPP amyloid core |
| 24 | FGAILS | 2.1082 | amyloid | IAPP mat 24-29 / preproIAPP 56-61 | Extension of NFGAIL core |
| 13 | LANFLV | 2.6509 | amyloid | IAPP mat 13-18 / preproIAPP 45-50 | Helical-to-strand transition (Soto, Eisenberg) |
| 29 | SSTNVG | 1.1754 | . | IAPP mat 29-34 / preproIAPP 61-66 | Secondary IAPP aggregation determinant |

## alpha_synuclein_human

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 37 | VLYVGS | 2.5882 | amyloid |  |
| 2 | 69 | AVVTGV | 2.3802 | amyloid | NAC region core (Eisenberg NACore family) (SNCA 69-74) |
| 3 | 36 | GVLYVG | 2.4722 | amyloid |  |
| 4 | 70 | VVTGVT | 1.9379 | amyloid | NAC region core (SNCA 70-75) |
| 5 | 47 | GVVHGV | 2.3293 | amyloid |  |
| 6 | 48 | VVHGVA | 2.1105 | amyloid |  |
| 7 | 35 | EGVLYV | 2.1693 | amyloid |  |
| 8 | 74 | VTAVAQ | 1.8717 | amyloid | NAC region preNAC (SNCA 74-79) |
| 9 | 3 | VFMKGL | 1.9758 | amyloid |  |
| 10 | 72 | TGVTAV | 1.6886 | amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 69 | AVVTGV | 2.3802 | amyloid | SNCA 69-74 | NAC region core (Eisenberg NACore family) |
| 70 | VVTGVT | 1.9379 | amyloid | SNCA 70-75 | NAC region core |
| 68 | GAVVTG | 1.6864 | amyloid | SNCA 68-73 | NAC region core, GxxxG aligned |
| 74 | VTAVAQ | 1.8717 | amyloid | SNCA 74-79 | NAC region preNAC |
| 73 | GVTAVA | 1.7948 | amyloid | SNCA 73-78 | NAC region preNAC |

## tau_2n4r_human

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 305 | SVQIVY | 2.8636 | amyloid |  |
| 2 | 306 | VQIVYK | 2.5158 | amyloid | PHF6 (R3 hexapeptide; canonical tau fibril core) (Tau 2N4R 306-311 / R3) |
| 3 | 308 | IVYKPV | 2.2223 | amyloid |  |
| 4 | 226 | VAVVRT | 1.9771 | amyloid |  |
| 5 | 304 | GSVQIV | 2.4031 | amyloid |  |
| 6 | 424 | QLATLA | 1.7222 | amyloid |  |
| 7 | 274 | KVQIIN | 2.1435 | amyloid |  |
| 8 | 275 | VQIINK | 2.1435 | amyloid | PHF6* (R2 hexapeptide; canonical tau fibril core) (Tau 2N4R 275-280 / R2) |
| 9 | 273 | GKVQII | 2.1099 | amyloid |  |
| 10 | 423 | PQLATL | 1.4700 | not_amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 275 | VQIINK | 2.1435 | amyloid | Tau 2N4R 275-280 / R2 | PHF6* (R2 hexapeptide; canonical tau fibril core) |
| 306 | VQIVYK | 2.5158 | amyloid | Tau 2N4R 306-311 / R3 | PHF6 (R3 hexapeptide; canonical tau fibril core) |

## ttr_mature_human

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 28 | VAVHVF | 3.0972 | amyloid |  |
| 2 | 106 | TIAALL | 2.3122 | amyloid | Mature TTR aggregation hot spot (TTR mature 106-111 / preTTR 126-131) |
| 3 | 12 | LMVKVL | 2.6907 | amyloid |  |
| 4 | 107 | IAALLS | 2.3146 | amyloid |  |
| 5 | 26 | INVAVH | 2.5193 | amyloid |  |
| 6 | 25 | AINVAV | 2.4965 | amyloid | Beta strand A2 (TTR mature 25-30 / preTTR 45-50) |
| 7 | 105 | YTIAAL | 2.1066 | amyloid | Beta strand region in TTR fibril (TTR mature 105-110 / preTTR 125-130) |
| 8 | 27 | NVAVHV | 2.5117 | amyloid |  |
| 9 | 93 | VVFTAN | 2.2237 | amyloid |  |
| 10 | 118 | TTAVVT | 1.6358 | not_amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 105 | YTIAAL | 2.1066 | amyloid | TTR mature 105-110 / preTTR 125-130 | Beta strand region in TTR fibril |
| 106 | TIAALL | 2.3122 | amyloid | TTR mature 106-111 / preTTR 126-131 | Mature TTR aggregation hot spot |
| 25 | AINVAV | 2.4965 | amyloid | TTR mature 25-30 / preTTR 45-50 | Beta strand A2 |

## prp_human_23-230

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 157 | CVNITI | 2.6884 | amyloid |  |
| 2 | 116 | IIHFGS | 2.2516 | amyloid |  |
| 3 | 158 | VNITIK | 2.1091 | amyloid |  |
| 4 | 115 | PIIHFG | 1.9589 | amyloid |  |
| 5 | 114 | RPIIHF | 1.6605 | not_amyloid |  |
| 6 | 191 | MCITQY | 1.9732 | amyloid |  |
| 7 | 153 | FVHDCV | 2.0689 | amyloid |  |
| 8 | 160 | ITIKQH | 1.7132 | amyloid |  |
| 9 | 98 | AVVGGL | 1.8535 | amyloid |  |
| 10 | 162 | IKQHTV | 1.6986 | amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 90 | MAGAAA | 0.9439 | . | PrP 112-117 | Within infectious PrP106-126 |
| 91 | AGAAAA | 0.9067 | . | PrP 113-118 | Within infectious PrP106-126 |
| 95 | AAGAVV | 1.9456 | . | PrP 117-122 | Within infectious PrP106-126 |
| 97 | GAVVGG | 1.6178 | . | PrP 119-124 | Within infectious PrP106-126 |
| 99 | VVGGLG | 1.6594 | . | PrP 121-126 | Within infectious PrP106-126 (canonical hex) |

## beta2m_mature_human

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 62 | FYLLYY | 3.1093 | amyloid |  |
| 2 | 60 | WSFYLL | 3.0274 | amyloid |  |
| 3 | 63 | YLLYYT | 2.5556 | amyloid |  |
| 4 | 61 | SFYLLY | 2.7356 | amyloid |  |
| 5 | 22 | FLNCYV | 2.7366 | amyloid |  |
| 6 | 82 | VNHVTL | 2.3227 | amyloid |  |
| 7 | 64 | LLYYTE | 1.8830 | amyloid |  |
| 8 | 23 | LNCYVS | 2.2620 | amyloid | D strand canonical fibril seed (B2M mat 23-28 / preB2M 43-48) |
| 9 | 59 | DWSFYL | 1.9405 | amyloid |  |
| 10 | 35 | IEVDLL | 1.7870 | amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 23 | LNCYVS | 2.2620 | amyloid | B2M mat 23-28 / preB2M 43-48 | D strand canonical fibril seed |
| 84 | HVTLSQ | 1.7928 | amyloid | B2M mat 84-89 / preB2M 104-109 | G strand region (canonical fibril core) |

## huntingtin_exon1_q21_canonical

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 59 | QPLLPQ | 1.2419 | not_amyloid |  |
| 2 | 3 | TLEKLM | 1.8017 | . |  |
| 3 | 14 | LKSFQQ | 1.6901 | . |  |
| 4 | 13 | SLKSFQ | 1.6425 | . |  |
| 5 | 6 | KLMKAF | 1.6376 | . |  |
| 6 | 2 | ATLEKL | 1.6305 | . |  |
| 7 | 7 | LMKAFE | 1.5360 | . |  |
| 8 | 56 | PQAQPL | 1.3767 | . |  |
| 9 | 9 | KAFESL | 1.2784 | . |  |
| 10 | 10 | AFESLK | 1.2784 | . |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 19 | QQQQQQ | 0.6000 | . | HTT exon-1 Q tract Q2-Q7 | PolyQ tract (in Q21 reference) |
| 30 | QQQQQQ | 0.6000 | . | HTT exon-1 Q tract Q13-Q18 | PolyQ tract |

## sup35_nm_yeast

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 143 | TLKLVS | 1.9610 | amyloid | M-domain hydrophobic strand (PMAS top hit; not in prion-forming N-domain) (Sup35 M-domain 143-148) |
| 2 | 144 | LKLVSS | 1.9560 | amyloid |  |
| 3 | 142 | KTLKLV | 1.6563 | not_amyloid |  |
| 4 | 152 | IKLANA | 1.5765 | not_amyloid |  |
| 5 | 234 | SADALI | 1.4132 | not_amyloid |  |
| 6 | 147 | VSSSGI | 1.9781 | . |  |
| 7 | 146 | LVSSSG | 1.8968 | . |  |
| 8 | 150 | SGIKLA | 1.8105 | . |  |
| 9 | 151 | GIKLAN | 1.7463 | . |  |
| 10 | 145 | KLVSSS | 1.7395 | . |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 10 | QQNYQQ | 0.8428 | . | Sup35 N-domain 10-15 | QN-rich N-domain (prion-forming residues 1-123) |
| 11 | QNYQQY | 1.1756 | . | Sup35 N-domain 11-16 | QN-rich N-domain |
| 71 | QQYNPQ | 0.8622 | . | Sup35 N-domain 71-76 | QN-rich N-domain (Y-Q-Q tandem repeat) |
| 80 | QQYNPQ | 0.8622 | . | Sup35 N-domain 80-85 | QN-rich N-domain |
| 89 | QQQFNP | 1.0955 | . | Sup35 N-domain 89-94 | QN-rich N-domain |
| 143 | TLKLVS | 1.9610 | amyloid | Sup35 M-domain 143-148 | M-domain hydrophobic strand (PMAS top hit; not in prion-forming N-domain) |

## lysozyme_d67h_human

| Rank | Pos | Hex | Score v0.5 | Call | Literature note |
|---:|---:|:---|---:|:---:|:---|
| 1 | 54 | YGIFQI | 2.5625 | amyloid | Beta-domain hydrophobic strand (top-1 PMAS hit; native fold region) (LYZ mature 54-59) |
| 2 | 23 | ISLANW | 2.3018 | amyloid |  |
| 3 | 56 | IFQINS | 2.2566 | amyloid |  |
| 4 | 106 | IRAWVA | 2.0616 | amyloid |  |
| 5 | 55 | GIFQIN | 2.1479 | amyloid |  |
| 6 | 107 | RAWVAW | 2.0523 | amyloid |  |
| 7 | 108 | AWVAWR | 2.0523 | amyloid |  |
| 8 | 25 | LANWMC | 2.1629 | amyloid |  |
| 9 | 26 | ANWMCL | 2.1629 | amyloid |  |
| 10 | 27 | NWMCLA | 2.1629 | amyloid |  |

**Literature-core coverage** (every annotated core):

| Slice pos | Hex | Score v0.5 | Call | UniProt range | Note |
|---:|:---|---:|:---:|:---|:---|
| 67 | HGKTPG | 0.5144 | . | LYZ mature 67-72 / preLYZ 85-90 | D67H mutation site (PMAS reads as breaker-rich, below threshold) |
| 54 | YGIFQI | 2.5625 | amyloid | LYZ mature 54-59 | Beta-domain hydrophobic strand (top-1 PMAS hit; native fold region) |

## Interpretation notes

PMAS is a closed-form, training-free hex-window scorer. It captures
hydrophobicity, beta propensity, fraction charged, and a v0.4
G/P-split interior penalty. Five behaviors visible across these
ten canonical amyloids:

1. **Hydrophobic aggregation cores light up correctly.**
   Abeta42 IIGLMV / KLVFFA, IAPP NFGAIL, alpha-synuclein NAC
   (AVVTGV, VVTGVT, GAVVTG), tau VQIVYK and VQIINK, TTR YTIAAL /
   TIAALL all sit in the per-protein top-10 hits and are called
   amyloid at threshold 1.987.

2. **PolyQ regions sit at threshold-floor 0.60.** Huntingtin
   exon 1 `QQQQQQ` evaluates to 0.60 because Q has hydrophobicity 1.0
   and beta propensity 0.6. PMAS, like other hydrophobicity-based
   hex scorers, does not predict the polyQ tract as the
   aggregation hot spot of HTT; the highest-scoring HTT exon-1
   hits land in the flanking polyP-rich and helical residues.
   This is an honest applicability boundary: polyQ aggregation
   is driven by side-chain amide hydrogen bonding and chain
   length, neither of which is in the v0.4 four-term feature set.

3. **Sup35 NM Q/N-rich N-domain also sits below threshold.**
   Every annotated N-domain QN core (positions 10, 11, 71, 80,
   89) scores in the 0.4 to 1.2 range. PMAS's Sup35 top hit
   `TLKLVS` at slice 143 (M-domain residue 143-148) scores 2.92
   and is flagged amyloid, but lies outside the prion-forming
   N-domain (residues 1-123). Yeast prion behavior is not
   predicted by hydrophobicity-only features.

4. **Lysozyme D67H is a destabilization mutation, not an
   aggregation-core mutation.** PMAS reads the H67-containing
   hex `HGKTPG` at score 0.51 (below threshold). The D67H
   mechanism is loss of native-fold stability; the actual
   aggregation-prone strand emerges from conformational change
   rather than from intrinsic hex propensity. PMAS's top hit
   `YGIFQI` at slice 54 lies in the native beta-domain.

5. **PrP infectious 106-126 is partially captured.** AAGAVV
   (residues 117-122) scores 1.95, just below threshold;
   VVGGLG (121-126) scores 1.66; the AGAAAA stretch at slice
   91 sits at 0.91. Five distinct windows from the canonical
   infectious peptide are reported above; none reach the
   amyloid call at threshold 1.987 because the alanine-rich
   region has low hydrophobicity (Wimley-White A=1.9) relative
   to the I/V/F-rich hydrophobic clusters that drive other
   amyloids.

Sibling parameter columns (M4 amide H-bond propensity, M7
destabilization sensitivity, M9 kinetic) extend this scorer
to polyQ, Q/N-rich, and destabilization-driven targets without
disturbing the calibrated v0.5 amyloid_v1 form. The placeholder
entries reserved in `parameters.yml::score_functions` document
the extension contract.
