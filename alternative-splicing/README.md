# Task 4: tissue-specific alternative splicing

The task predicts PSI deviations across 56 ordered tissues from two
transcript-oriented inputs:

- `acceptor_sequence`: 300 nt intronic + 100 nt exonic
- `donor_sequence`: 100 nt exonic + 300 nt intronic

`sequence` is the serialized acceptor+donor concatenation; consumers should
prefer the two explicit sequence columns.

The two 400-nt genomic windows are not uniformly non-contiguous. Of 50,956
rows, 42,374 overlap, 103 are contiguous, and 8,479 have a gap.
`arm_relationship` and `arm_overlap_or_gap_length` record the row-specific
layout without changing either model arm.

## Source splits

- Train: chr4/6/8/10-22/X/Y, 38,028 rows
- Test: chr2/3/5, 11,840 rows
- Initial validation: chr1/7/9, 11,955 rows
- Distributed validation: additionally `nanstd(PSI / 100) > 0.1`, 1,088 rows

Tiny public-source CSV serialization differences are treated as numerical,
not byte, equivalence.

No external final processed HDF5 was released. Targets, masks, split order, and
sequence arms are independently reconstructed from the pinned CSVs and hg38;
all emitted sequence arms re-extract exactly from their recorded coordinates.

## Target

`label` is the evaluator-compatible fixed-size 56-value vector:

```text
logit(tissue PSI) - mean(logit(observed tissue PSI))
```

`target_mean_logit` is that per-exon mean of observed tissue logits. Tang's
preprocessing notebook instead trained on
`logit(tissue PSI) - logit(mean tissue PSI)`; those values remain available as
`aux_target_tang_delta_logit`, and the Tang-compatible `delta_logit.h5`
intermediate remains exact. The Tang archive itself contains the PSI CSVs, not
a target HDF5.

For observed tissues, Tang's scalar `logit(mean PSI)` baseline can be recovered
without another duplicate column:

```text
label + target_mean_logit - aux_target_tang_delta_logit
```

`label_mask` is mandatory for missing tissues. Apply the mask before reducing
the training loss; masked values are missing, not zero. For released-code
evaluation, compute Spearman correlation separately for each tissue using test
rows where both `evaluation_included` and that tissue's `label_mask` entry are
true. The paper figure says Pearson, so reports must name the chosen protocol.
Against the pinned MTSplice predictions, the 56 per-tissue Spearman
correlations have mean 0.25733 and median 0.26145 on 1,621 eligible test exons.

The complete zero-based tissue order is:

```text
 0  Retina - Eye
 1  RPE/Choroid/Sclera - Eye
 2  Subcutaneous - Adipose
 3  Visceral (Omentum) - Adipose
 4  Adrenal Gland
 5  Aorta - Artery
 6  Coronary - Artery
 7  Tibial - Artery
 8  Bladder
 9  Amygdala - Brain
10  Anterior cingulate - Brain
11  Caudate nucleus - Brain
12  Cerebellar Hemisphere - Brain
13  Cerebellum - Brain
14  Cortex - Brain
15  Frontal Cortex - Brain
16  Hippocampus - Brain
17  Hypothalamus - Brain
18  Nucleus accumbens - Brain
19  Putamen - Brain
20  Spinal cord (C1) - Brain
21  Substantia nigra - Brain
22  Mammary Tissue - Breast
23  EBV-xform lymphocytes - Cells
24  Leukemia (CML) - Cells
25  Xform. fibroblasts - Cells
26  Ectocervix - Cervix
27  Endocervix - Cervix
28  Sigmoid - Colon
29  Transverse - Colon
30  Gastroesoph. Junc. - Esophagus
31  Mucosa - Esophagus
32  Muscularis - Esophagus
33  Fallopian Tube
34  Atrial Appendage - Heart
35  Left Ventricle - Heart
36  Cortex - Kidney
37  Liver
38  Lung
39  Minor Salivary Gland
40  Skeletal - Muscle
41  Tibial - Nerve
42  Ovary
43  Pancreas
44  Pituitary
45  Prostate
46  Not Sun Exposed - Skin
47  Sun Exposed (Lower leg) - Skin
48  Ileum - Small Intestine
49  Spleen
50  Stomach
51  Testis
52  Thyroid
53  Uterus
54  Vagina
55  Whole Blood
```

`../manifest.json` is the machine-readable source for this order, and
verification requires this self-contained display to match it. No omitted
sidecar is required to interpret the vectors.

## Coordinates

Exon/intron and acceptor/donor coordinates are zero-based, half-open hg38.
All sequence segments are independently re-extracted during verification.

## Sources and license

- Pinned MTSplice commit `8cef8d202cee5d864786bf5a7610ce8527c6e3cc`
- Ling et al., <https://doi.org/10.1038/s41467-019-14020-5>
- Cheng et al., <https://doi.org/10.1186/s13059-021-02273-7>
