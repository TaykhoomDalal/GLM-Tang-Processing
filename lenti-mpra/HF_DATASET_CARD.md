---
pretty_name: GLM-Tang lentiMPRA
license: other
tags:
- biology
- genomics
- regulatory-genomics
- mpra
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

# GLM-Tang lentiMPRA

The exact 230-nt reporter inputs and orientation-specific activity targets
used by the released Tang et al. benchmark for HepG2 and K562.

The split follows the released archive/code: folds 1-8 train, 9 validation,
and 10 test. This is approximately 80/10/10, despite the paper Methods text
describing 70/10/20.

`sequence` is the exact reporter input. hg38 coordinates are author-supplied
Table S3 metadata and do not replace the reporter sequence.

See the release manifest for the processing revision, hashes, and Arrow
schemas. Dataset terms are summarized in the processing repository NOTICE.

