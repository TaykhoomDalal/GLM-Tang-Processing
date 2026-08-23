---
pretty_name: GLM-Tang ChIP-seq
license: other
tags:
- biology
- genomics
- chip-seq
- transcription-factor-binding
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

# GLM-Tang ChIP-seq

The exact 200-nt Tang benchmark inputs for ten GM12878 transcription-factor
binding tasks. Positives are tied to the published factor peak files and
negatives to GM12878 DNase file `ENCFF235KUD`.

`sequence` is always the archived benchmark input. Nullable
`hg38_sequence` and hg38 coordinates are strict center-liftover derivatives
and must not be substituted silently.

`split_leakage` marks archived duplicate sequence groups spanning splits.
See the release manifest for processing provenance, hashes, and schemas.

