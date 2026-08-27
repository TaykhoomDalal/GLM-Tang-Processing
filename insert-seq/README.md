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

`label` is bit-exact float32
`np.log(totalRNA_average + np.float32(1))`, matching the released evaluator.
The previous `log1p` expression differed for 4,302 rows (maximum absolute
difference `2.38e-7`) and is not retained as a duplicate target. Raw total RNA
and the two auxiliary targets remain explicitly namespaced and excluded from
features by `../manifest.json`.

The public source contains 16,461 rows, while the archive retains 11,417.
The archive split is exactly recovered from Supplementary Table 2: within each
full source `class`, the first `ceil(n/10)` rows are test, the next
`ceil(n/10)` validation, and the remainder train; `160-333` windows are then
forced to train. This explains their complete train-only confounding (1,721
retained rows). `data.parquet` preserves this archive identity.

`data-evaluation.parquet` instead assigns complete `locus_group_id` groups to a
deterministic class/window-stratified 70/10/20 split: 7,989 train, 1,144
validation, and 2,284 test rows. No locus group crosses splits, and every
class/window stratum with at least three groups is represented in all three.

Supplementary Table 2 supplies row-level category/class/window/barcode/name
provenance. It provides zero-based, half-open GRCm38/mm10 coordinates for
10,346 archived rows. Of the 1,071 rows without complete coordinates, 1,059
are randomized controls and 12 are non-synthetic mRNA-end rows whose source
table omits a locus. Six published intervals span 172 bases despite their
173-nt sequences; the source coordinates are retained without inventing a
corrected interval. No hg38 coordinates are added.

`locus_group_id` uses the source `name`, with the unique sequence ID only as a
fallback for the 12 unnamed rows. The archived split separates 424 such groups
across partitions, affecting 848 rows; the corrected view removes that leakage.

## Sources and license

- Vlaming et al., <https://doi.org/10.1038/s41594-022-00785-9>
- GEO GSE178230
- Tang archive 11583224, CC BY 4.0
