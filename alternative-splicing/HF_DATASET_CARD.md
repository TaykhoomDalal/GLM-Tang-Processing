---
pretty_name: "GLM-Tang Task 4: Tissue-specific Alternative Splicing"
license: other
tags:
- biology
- genomics
- rna
- splicing
- alternative-splicing
- multitask-regression
- benchmark
- hg38
- parquet
configs:
- config_name: default
  data_files:
  - split: train
    path: train.parquet
  - split: validation
    path: validation.parquet
  - split: test
    path: test.parquet
---

# GLM-Tang Task 4: Tissue-specific Alternative Splicing

This dataset contains the cassette-exon prediction task used in Task 4 of
Tang et al. Given sequence around the splice acceptor and donor, predict
tissue-specific exon inclusion across 56 tissues.

## Loading

```python
from datasets import load_dataset

dataset = load_dataset("Taykhoom/alternative-splicing-glm-tang")
train = dataset["train"]
validation = dataset["validation"]
test = dataset["test"]
```

## Dataset size

| Split | Rows | Evaluation-eligible rows |
|---|---:|---:|
| `train` | 38,028 | 5,343 |
| `validation` | 1,088 | 884 |
| `test` | 11,840 | 1,621 |
| **Total** | **50,956** | **7,848** |

The validation chromosome split originally contains 11,955 chr1/7/9 exons.
Tang's distributed validation CSV additionally applies:

```python
nanstd(PSI / 100) > 0.1
```

which leaves the 1,088 rows published here.

## Model input

The model receives two non-contiguous, transcript-oriented 400 nt inputs:

```text
acceptor_sequence = 300 nt upstream intron + 100 nt exon
donor_sequence    = 100 nt exon + 300 nt downstream intron
```

`sequence` is the serialized concatenation:

```text
acceptor_sequence + donor_sequence
```

It is not one contiguous genomic interval. Generic sequence models should
consume the two explicit sequence columns or otherwise respect the boundary at
index 400.

## Target representation

For each exon and tissue:

1. source PSI `-1` becomes missing;
2. percentage PSI is divided by 100;
3. PSI is clipped to `[1e-5, 1 - 1e-5]`;
4. PSI and the per-exon mean are logit transformed;
5. the target is:

```text
label[tissue] = logit(PSI[tissue]) - target_mean_logit
```

`label` is a fixed-size 56-value vector. `label_mask` is a fixed-size boolean
vector and is mandatory: 18,791 rows contain at least one missing tissue,
totaling 321,222 masked target values.

Absolute PSI logits can be reconstructed as:

```python
absolute_logit = label + target_mean_logit
psi = sigmoid(absolute_logit)
```

The released model uses a masked KL-like loss. The released evaluation code
computes Spearman correlation per tissue on rows where
`evaluation_included == True`; the paper figure text calls the metric Pearson,
so users should state explicitly which protocol they follow.

## Tissue order

The exact order is pinned in the release manifest and processing task contract:

```text
Retina; RPE/Choroid/Sclera; Subcutaneous Adipose; Visceral Adipose;
Adrenal; Aorta; Coronary Artery; Tibial Artery; Bladder;
13 brain regions; Breast; EBV lymphocytes; CML; fibroblasts;
Ectocervix; Endocervix; Sigmoid Colon; Transverse Colon;
three Esophagus tissues; Fallopian Tube; two Heart tissues;
Kidney Cortex; Liver; Lung; Salivary Gland; Skeletal Muscle;
Tibial Nerve; Ovary; Pancreas; Pituitary; Prostate; two Skin tissues;
Ileum; Spleen; Stomach; Testis; Thyroid; Uterus; Vagina; Whole Blood
```

Use the complete names from the processing repository's
`task_contracts.json` rather than relying on this abbreviated display.

## Columns

| Column group | Description |
|---|---|
| `split`, `example_id`, `source_index` | Released partition, ASCOT exon ID, and source CSV index. |
| `sequence`, `acceptor_sequence`, `donor_sequence`, `sequence_layout` | Serialized and explicit two-arm model inputs. |
| `label`, `label_mask` | Fixed-size 56-value delta-logit target and observation mask. |
| `target_mean_logit`, `target_observed_tissue_count` | Target-derived baseline and number of observed tissues; not input features. |
| `evaluation_included` | At least 10 observed tissues and maximum PSI deviation from the exon mean of at least 0.2. |
| `chrom`, `start`, `end`, `strand` | Zero-based, half-open hg38 exon coordinates and transcript strand. |
| `intron_start`, `intron_end` | Zero-based, half-open ASCOT exon-boundary interval. |
| `acceptor_chrom_start/end`, `donor_chrom_start/end` | Genomic coordinates of the two 400 nt input arms. |
| `acceptor_window_start/end`, `donor_window_start/end` | Segment offsets in serialized `sequence`. |
| `acceptor_junction_in_sequence`, `donor_junction_in_sequence` | Splice-junction indices in serialized `sequence`. |
| `exon_id`, `gene_id`, `gene_symbol`, `gene_type` | ASCOT/Ensembl event and gene metadata. |
| `genome_build`, `sequence_matches_hg38`, `coordinates_source_provided` | Reference-build and coordinate provenance. |

## Genome and annotation provenance

Sequences are extracted from the pinned UCSC hg38 FASTA and independently
validated against both input-arm coordinates.

ASCOT identifies events through splice-junction evidence rather than a fixed
GENCODE annotation release. The dataset therefore has no single GENCODE
version defining the event set. Reported `gene_id` values are versioned
Ensembl identifiers from the historical ASCOT/GTEx snapshot.

## Processing and verification

The pinned MTSplice source, exact split membership, validation filter,
sequence extraction, target equations, missing-value masks, and output hashes
are available at:

https://github.com/TaykhoomDalal/GLM-Tang-Processing/tree/main/alternative-splicing

## Sources and citation

Tang, Z. et al. *Genome Biology* 26, 203 (2025).
https://doi.org/10.1186/s13059-025-03674-8

Ling, J. P. et al. *ASCOT identifies key regulators of neuronal
subtype-specific splicing*. Nature Communications 11, 137 (2020).
https://doi.org/10.1038/s41467-019-14020-5

Cheng, J., Çelik, M. H., Kundaje, A. & Gagneur, J. *MTSplice predicts effects
of genetic variants on tissue-specific splicing*. Genome Biology 22 (2021).
https://doi.org/10.1186/s13059-021-02273-7

## License

The MTSplice repository is MIT licensed. This dataset does not assign a new
license to the historical ASCOT/GTEx measurements. Users must follow the
applicable ASCOT, GTEx, and source-publication terms.

