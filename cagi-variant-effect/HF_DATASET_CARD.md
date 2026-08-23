---
pretty_name: GLM-Tang CAGI variant effects
license: other
tags:
- biology
- genomics
- variant-effect
- mpra
- parquet
configs:
- config_name: paper-230
  data_files:
  - split: test
    path: paper-230.parquet
- config_name: all-230
  data_files:
  - split: test
    path: all-230.parquet
- config_name: all-512
  data_files:
  - split: test
    path: all-512.parquet
- config_name: all-998
  data_files:
  - split: test
    path: all-998.parquet
- config_name: all-4096
  data_files:
  - split: test
    path: all-4096.parquet
- config_name: all-5994
  data_files:
  - split: test
    path: all-5994.parquet
---

# GLM-Tang CAGI variant effects

The default `paper-230` configuration contains the 5,056 LDLR, SORT1, F9,
and PKLR variants evaluated in the paper, using exact 230-nt hg19 benchmark
inputs. The `all-*` configurations retain all 18,442 valid variants at every
window length used by the released model notebooks.

`sequence` and `alt_sequence` are exact hg19 benchmark inputs.
`hg38_sequence` and `hg38_alt_sequence` are explicit derived annotations.
The variant is at `variant_index`.

See the release manifest for processing provenance, hashes, and schemas.

