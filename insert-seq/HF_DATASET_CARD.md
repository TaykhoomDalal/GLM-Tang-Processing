---
pretty_name: GLM-Tang INSERT-seq
license: other
tags:
- biology
- genomics
- rna
- reporter-assay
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

# GLM-Tang INSERT-seq

Synthetic 173-nt mouse-ESC reporter inserts. `label` is
`log1p(totalRNA_average)`, matching the released training and evaluation code.
The raw total-RNA value and two auxiliary assay targets are clearly
namespaced and must not be used as input features.

These are synthetic inserts and intentionally have no genome coordinates.
See the release manifest for processing provenance, hashes, and schemas.

