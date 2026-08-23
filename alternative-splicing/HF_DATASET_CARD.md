---
pretty_name: GLM-Tang alternative splicing
license: other
tags:
- biology
- genomics
- rna
- alternative-splicing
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

# GLM-Tang alternative splicing

Tissue-specific cassette-exon prediction across 56 ordered tissues.

The model input is two non-contiguous transcript-oriented sequences:
`acceptor_sequence` and `donor_sequence`, each 400 nt. `sequence` is their
serialized concatenation and must be consumed with the documented boundary.

`label` is a fixed-size 56-value delta-logit vector. `label_mask` is mandatory
for missing tissues, and `target_mean_logit` reconstructs absolute PSI logits.
Use `evaluation_included` for the released test evaluation subset.

See the release manifest and task contract for tissue order and metrics.

