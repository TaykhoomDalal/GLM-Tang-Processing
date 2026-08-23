# Quantified hg38 annotation impact

Canonical `sequence` fields remain the exact benchmark inputs. The table
quantifies only explicit hg38 annotations.

| Task | Rows without hg38 coordinates | Benchmark inputs differing from hg38 derivative | Coordinate ambiguity |
|---|---:|---:|---:|
| lentiMPRA | 0 | 1,164 / 639,180; 2,040 total core edit operations | Table S3 supplies one author-assigned locus per row; this is not claimed as sequence uniqueness |
| ChIP-seq | 30 / 374,616 | 1,374 mapped rows; 3,743 total edit operations, maximum 50 | 565 rows have multiple published source-BED candidates; strict center liftovers are unique for all mapped rows |
| CAGI paper-230 | 0 / 5,056 | 0 | All official variants lift uniquely |
| CAGI all-loci configs | 0 / 18,442 | 1,773 MSMB rows are reverse-complemented on hg38 | All variants lift uniquely |
| Alternative splicing | 0 | 0 | Coordinates are supplied by ASCOT |
| INSERT-seq | Not applicable | Not applicable | Synthetic inserts have no genomic locus |
| eCLIP | 0 | 0 | 3,620 rows have multiple genome-wide exact loci; 123 remain ambiguous within the preferred primary/non-primary tier |

No task silently substitutes the hg38 derivative for the published benchmark
input.

