---
pretty_name: "GLM-Tang Task 3: CAGI Regulatory Variant Effects"
license: other
tags:
- biology
- genomics
- dna
- regulatory-genomics
- variant-effect-prediction
- massively-parallel-reporter-assay
- zero-shot
- benchmark
- hg19
- hg38
- parquet
configs:
- config_name: paper-230
  data_files:
  - split: test
    path: paper-230.parquet
- config_name: all-230
  data_files:
  - split: test
    path: all-230.parquet
- config_name: all-512
  data_files:
  - split: test
    path: all-512.parquet
- config_name: all-998
  data_files:
  - split: test
    path: all-998.parquet
- config_name: all-4096
  data_files:
  - split: test
    path: all-4096.parquet
- config_name: all-5994
  data_files:
  - split: test
    path: all-5994.parquet
- config_name: assay-constructs
  data_files:
  - split: test
    path: assay-constructs.parquet
---

# GLM-Tang Task 3: CAGI Regulatory Variant Effects

This dataset packages the saturation-mutagenesis MPRA variants used for
Task 3 of Tang et al. The task is zero-shot variant-effect prediction:
compare a reference sequence with a matched single-nucleotide alternate
sequence and test whether the model score tracks the measured regulatory
effect.

## Choosing a configuration

| Config | Rows | Sequence length | Intended use |
|---|---:|---:|---|
| `paper-230` | 5,056 | 230 nt | Official LDLR/SORT1/F9/PKLR paper subset. |
| `all-230` | 18,442 | 230 nt | All valid released variants at the paper context length. |
| `all-512` | 18,442 | 512 nt | GPN model input. |
| `all-998` | 18,442 | 998 nt | DNABERT2 and HyenaDNA model input. |
| `all-4096` | 18,442 | 4,096 nt | Sei model input and notebook-compatible one-hot output. |
| `all-5994` | 18,442 | 5,994 nt | Nucleotide Transformer model input. |
| `assay-constructs` | 5,061 | 343–640 nt | Full GEO insert pairs in assay orientation; construct-faithful analysis, not a Tang model window. |

Use `paper-230` for the paper-level benchmark unless reproducing a specific
released model notebook that requires another sequence length. Use
`assay-constructs` only when the physical reporter insert, rather than the
historical genomic model window, is the intended sequence context.

## Loading

```python
from datasets import load_dataset

paper = load_dataset(
    "Taykhoom/cagi-variant-effect-glm-tang",
    "paper-230",
    split="test",
)

nt_context = load_dataset(
    "Taykhoom/cagi-variant-effect-glm-tang",
    "all-5994",
    split="test",
)
```

## Official evaluation subset

The `paper-230` configuration contains:

| Element | Cell line | Rows |
|---|---|---:|
| `LDLR` | HepG2 | 955 |
| `SORT1` | HepG2 | 1,788 |
| `F9` | HepG2 | 904 |
| `PKLR` | K562 | 1,409 |
| **Total** |  | **5,056** |

Compute Pearson correlation separately for each element. The paper summarizes
HepG2 using the mean correlation across LDLR, SORT1, and F9.

The released notebooks differ in whether a model score is signed or converted
to an absolute magnitude. Follow the scoring convention for the model being
reproduced; the dataset does not silently modify the signed experimental
`label`.

## Sequence and allele contract

In `paper-230` and the five `all-*` configs, `sequence` and `alt_sequence` are
exact GRCh37/hg19 benchmark inputs.

- They differ at exactly `variant_index`.
- `variant_index = window_length // 2 - 1`.
- `source_pos` is one-based.
- `source_start`/`source_end` are zero-based, half-open sequence-window
  coordinates.
- `source_ref` and `source_alt` use forward-genome hg19 orientation.

The explicit hg38 derivative is stored separately:

- `hg38_sequence`
- `hg38_alt_sequence`
- `chrom`, `start`, `end`, `pos`, `ref`, `alt`, `strand`

No model should substitute the hg38 fields when reproducing Tang's original
benchmark input.

### Assay-oriented config

In `assay-constructs`, `sequence` and `alt_sequence` are full GEO insert
constructs. F9 (343 nt), LDLR (358 nt), and SORT1 (640 nt) use forward-genomic
orientation; PKLR (510 nt) uses the reverse complement. Every pair differs at
exactly one focal base.

The pinned insert alignments are exact for F9, LDLR, and PKLR. SORT1 aligns
across 601 genomic bases with two template/reference mismatches, at hg19
positions 109817479 and 109817590; six rows cover those loci. The builder
inserts both declared alleles into the template, so none of those pairs is a
no-op. Three F9 and two SORT1 variants at insert index 19 are real assay
constructs just outside the exact genomic alignment; their source/assay
reference is `C` while hg19 has `G`. Consequently this view has 5,061 rows,
while `historical_benchmark_included` is true for the 5,056 rows that also pass
Tang's genomic reference check.

## Columns

| Column group | Description |
|---|---|
| `split`, `sequence`, `label`, `example_id`, `alt_sequence` | Test-only benchmark input pair, signed experimental effect, and stable variant/experiment ID. |
| `source_index`, `window_length`, `variant_index` | Deterministic archive-order row, sequence length, and focal index. |
| `regulator`, `source_set`, `cell_line`, `evaluation_included` | Element, challenge/release source, assay cell line, and official-subset flag. |
| `confidence` | Source confidence score in `[0, 1]`. |
| `source_chrom`, `source_start`, `source_end`, `source_pos` | GRCh37/hg19 chromosome, window, and one-based variant position. |
| `source_ref`, `source_alt`, `source_strand`, `source_genome_build` | Original hg19 alleles, plus strand, and build. |
| `chrom`, `start`, `end`, `pos`, `ref`, `alt`, `strand`, `genome_build` | GRCh38 locus, sequence window, one-based position, and normalized alleles. |
| `liftover_unique`, `liftover_strand`, `allele_transformation` | Liftover confidence/orientation and any allele reverse complementation. |
| `hg38_sequence`, `hg38_alt_sequence` | Derived GRCh38 reference/alternate sequence pair at the same context length. |
| `sequence_matches_hg38` | Whether the exact hg19 benchmark sequence equals the derived hg38 sequence. |

The assay config instead uses `source_file`/`source_row` provenance,
`historical_source_index`, `historical_benchmark_included`,
`source_reference_matches_hg19`, `assay_orientation`, `assay_template_ref`,
and `assay_reference_matches_template`. It has no full-insert genomic interval:
the aligned genomic segment and vector flanks do not define one contiguous
reference-genome window.

## Processing decisions

The source TSV positions are one-based GRCh37/hg19 coordinates. The released
notebook validates the reference base in a 4,096 nt context and retains 18,442
of 18,463 rows. This release applies that same valid-row set to every model
context length.

All retained variants lift uniquely to hg38. In the all-loci configs, 1,773
MSMB rows cross a reverse-strand chain and have hg38 alleles reverse
complemented. None of the 5,056 official paper rows require that
transformation.

The original notebook iterates over an unsorted filesystem directory, so its
historical global row order is not recoverable. This release pins Tang archive
member order and stable `example_id` values.

## Processing and verification

The input TSV checks, exact model-length extraction, one-hot reconstruction,
GEO insert alignment and focal-substitution checks, liftover validation,
target verification, and the root manifest contract are documented at stable
repository links:

- Processing repository:
  https://github.com/TaykhoomDalal/GLM-Tang-Processing/tree/main
- Task documentation:
  https://github.com/TaykhoomDalal/GLM-Tang-Processing/blob/main/cagi-variant-effect/README.md
- Reproducibility manifest:
  https://github.com/TaykhoomDalal/GLM-Tang-Processing/blob/main/manifest.json

## Sources and citation

Tang, Z. et al. *Genome Biology* 26, 203 (2025).
https://doi.org/10.1186/s13059-025-03674-8

Kircher, M. et al. *Saturation mutagenesis of twenty disease-associated
regulatory elements at single base-pair resolution*. Nature Communications
10, 3583 (2019).
https://doi.org/10.1038/s41467-019-11526-w

Source accession: GEO GSE126550.

## License

The Tang archive is CC BY 4.0. GEO and the Kircher portal do not attach a
separate Creative Commons license to all underlying assay files. Users must
retain source attribution and follow the original data terms.
