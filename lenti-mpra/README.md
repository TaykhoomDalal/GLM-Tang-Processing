# Task 1: lentiMPRA activity

The task predicts orientation-specific reporter activity from the exact
230-nt synthesized input:

```text
15-nt adapter + 200-nt regulatory element + 15-nt adapter
```

## Reproduction boundary

Tang released ten HDF5 folds but not the Table S3/S6-to-HDF5 writer. The HDF5
files are therefore authoritative. Folds 1-8 are train, 9 validation, and 10
test. This matches the released code/archive and is approximately 80/10/10,
despite the paper Methods text describing 70/10/20.

`label` is the orientation-specific `y` value. The orientation-averaged
Tang `y_avg` value is retained as
`aux_target_tang_normalized_activity_average`. The exact Supplementary Table
S6 `Observed log2(RNA/DNA)` value is joined by fold and element name as
`aux_target_table_s6_observed_log2_rna_dna`; reversed design names map back to
their unsuffixed Table S6 element.

The join covers every row. Tang `y_avg` is an affine normalization of the
Table S6 value: slope/intercept 0.7291221908/-0.2190302783 in HepG2 and
0.4847236142/-0.0979363992 in K562 (maximum residual below `2e-7`). Primary
`label` and all HDF5 fold semantics remain unchanged.

## Output

`data.parquet` contains 639,180 rows:

- exact reporter `sequence`;
- stable row, reverse-complement-group, cell-specific CRE, and cross-cell CRE
  identifiers;
- released split/fold and cell line;
- Table S3 element identity and author-assigned hg38 coordinates;
- comparison flags/edit distance between the assayed 200-nt core and hg38;
- explicit target-derived and cross-cell split-leakage metadata.

Table S3 coordinates may span more than 200 hg38 bases because the assembly
interval can contain insertions. They do not change the fixed 200-nt assayed
core. Table S3 supplies one author-assigned locus per row; it is not evidence
that the sequence is unique in the genome. Of 639,180 reporter cores, 638,016
match the oriented hg38 interval exactly. The remaining 1,164 rows contain
2,040 total edit operations.

All columns and Arrow types are pinned under `outputs` in `../manifest.json`.

## Sources and license

- Tang archive: Zenodo 11583224, CC BY 4.0
- Agarwal et al. supplementary release: Zenodo 10558183, CC BY 4.0
- Agarwal et al., <https://doi.org/10.1038/s41586-024-08430-9>
