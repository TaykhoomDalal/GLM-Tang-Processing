# Task 5: INSERT-seq RNA output

The task predicts RNA output for synthetic 173-nt inserts assayed in mouse
embryonic stem cells.

Every archived sequence maps uniquely to the 175-nt GEO FASTA after removing
one terminal base from each end. All three HDF5 target columns match the GEO
table after exact float32 conversion:

1. `totalRNA_average`
2. `runonRNA_average`
3. `sortseq_average`

`label` is `log1p(totalRNA_average)`, matching the released training and
evaluation code. Raw total RNA and the two auxiliary targets are explicitly
namespaced and excluded from features by `../task_contracts.json`.

The public source contains 16,461 rows, while the archive retains 11,417.
The source-row selection and 80/10/10 split seed were not released, so row
membership and split are archive-exact rather than independently regenerated.

These are synthetic inserts and intentionally have no genomic coordinates.

## Sources and license

- Vlaming et al., <https://doi.org/10.1038/s41594-022-00785-9>
- GEO GSE178230
- Tang archive 11583224, CC BY 4.0

