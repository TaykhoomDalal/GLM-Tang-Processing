# Task 3: CAGI regulatory variant effects

This zero-shot task compares reference and alternate sequences for
saturation-mutagenesis MPRA variants.

## Outputs

- `data.parquet`: official 5,056-row, 230-nt LDLR/SORT1/F9/PKLR paper view
- `data-230-all.parquet`
- `data-512-all.parquet`
- `data-998-all.parquet`
- `data-4096-all.parquet`
- `data-5994-all.parquet`
- `data-assay.parquet`: 5,061 full GEO assay-insert construct pairs

The five all-loci files retain the 18,442 variants passing the released hg19
reference check at every window length used by Tang's model notebooks.

In the historical window configs, `sequence` and `alt_sequence` are exact hg19
benchmark inputs. The variant is at `variant_index = length // 2 - 1`. hg38
coordinates, normalized alleles, and `hg38_*` sequences are explicit derived
columns.

The assay view is deliberately separate: its `sequence` and `alt_sequence`
are the full pinned GEO insert constructs in assay orientation. LDLR, F9, and
SORT1 are forward-genomic; all 1,409 PKLR rows are reverse-complement oriented.
Each construct pair differs at exactly `variant_index`.

The assay template is not always the hg19 reference. SORT1 has two internal
template/reference mismatches, affecting six variant rows; the reference and
alternate construct sequences are therefore built by inserting the declared
assay-oriented alleles into the template, preventing no-op substitutions.
Three F9 and two SORT1 variants lie at insert index 19, immediately outside the
exact genomic alignment. Their source/assay reference is `C` while hg19 has
`G`; `source_reference_matches_hg19` exposes this mismatch. They are present
in the 5,061-row assay view but were excluded by Tang's hg19 reference check,
leaving 5,056 historical paper rows.

All variants lift uniquely. The 1,773 MSMB rows in all-loci configurations
cross a reverse-strand chain and are reverse-complemented; none of the 5,056
official rows require that transformation.

The notebook's unsorted filesystem order is unavailable. Tang archive-member
order and stable `example_id` values are pinned instead.

No external final processed HDF5 was released. Verification reconstructs the
expected rows, targets, alleles, sequences, and 4,096-nt one-hot arrays from
the immutable TSV inputs and pinned references. It also validates the full GEO
insert alignments (including the exact PKLR reverse complement and the two
SORT1 template mismatches) rather than claiming genomic reference identity for
the assay constructs.

## Evaluation

Compute Pearson correlation separately for LDLR, SORT1, F9, and PKLR.
The released notebooks differ in whether model scores are signed or absolute;
the selected scoring protocol must be followed explicitly.

## Sources and license

- Kircher et al., <https://doi.org/10.1038/s41467-019-11526-w>
- GEO GSE126550
- Tang archive 11583224, CC BY 4.0
