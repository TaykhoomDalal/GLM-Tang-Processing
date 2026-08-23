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

The five all-loci files retain the 18,442 variants passing the released hg19
reference check at every window length used by Tang's model notebooks.

`sequence` and `alt_sequence` are exact hg19 benchmark inputs. The variant is
at `variant_index = length // 2 - 1`. hg38 coordinates, normalized alleles,
and `hg38_*` sequences are explicit derived columns.

All variants lift uniquely. The 1,773 MSMB rows in all-loci configurations
cross a reverse-strand chain and are reverse-complemented; none of the 5,056
official rows require that transformation.

The notebook's unsorted filesystem order is unavailable. Tang archive-member
order and stable `example_id` values are pinned instead.

No external final processed HDF5 was released. Verification reconstructs the
expected rows, targets, alleles, sequences, and 4,096-nt one-hot arrays from
the immutable TSV inputs and pinned references rather than claiming an
unavailable external output hash.

## Evaluation

Compute Pearson correlation separately for LDLR, SORT1, F9, and PKLR.
The released notebooks differ in whether model scores are signed or absolute;
the selected scoring protocol must be followed explicitly.

## Sources and license

- Kircher et al., <https://doi.org/10.1038/s41467-019-11526-w>
- GEO GSE126550
- Tang archive 11583224, CC BY 4.0
