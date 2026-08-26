# Task 5: INSERT-seq RNA output

The task predicts RNA output for 173-nt reporter inserts assayed in mouse
embryonic stem cells. Most rows are mm10-derived sequences; only the
`randomized_control` rows are synthetic controls.

Every archived sequence maps uniquely to the 175-nt GEO FASTA after removing
one terminal base from each end. All three HDF5 target columns match the GEO
table after exact float32 conversion:

1. `totalRNA_average`
2. `runonRNA_average`
3. `sortseq_average`

`label` is `log1p(totalRNA_average)`, matching the released training and
evaluation code. Raw total RNA and the two auxiliary targets are explicitly
namespaced and excluded from features by `../manifest.json`.

The public source contains 16,461 rows, while the archive retains 11,417.
The source-row selection and 80/10/10 split seed were not released, so row
membership and split are archive-exact rather than independently regenerated.

Supplementary Table 2 supplies row-level category/class/window/barcode/name
provenance. It provides zero-based, half-open GRCm38/mm10 coordinates for
10,346 archived rows. Of the 1,071 rows without complete coordinates, 1,059
are randomized controls and 12 are non-synthetic mRNA-end rows whose source
table omits a locus. Six published intervals span 172 bases despite their
173-nt sequences; the source coordinates are retained without inventing a
corrected interval. No hg38 coordinates are added.

`locus_group_id` uses the source `name`, with the unique sequence ID only as a
fallback for the 12 unnamed rows. The archived split separates 424 such groups
across partitions, affecting 848 rows. Strict evaluation should group or
exclude these rows rather than treating every insert as independent.

## Sources and license

- Vlaming et al., <https://doi.org/10.1038/s41594-022-00785-9>
- GEO GSE178230
- Tang archive 11583224, CC BY 4.0
