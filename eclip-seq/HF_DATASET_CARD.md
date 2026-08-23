---
pretty_name: GLM-Tang eCLIP
license: other
tags:
- biology
- genomics
- rna
- eclip
- rna-binding-protein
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

# GLM-Tang eCLIP

The exact 200-nt K562 sequence inputs and binary labels for ten RBP tasks.
Coordinates are exact hg38 sequence matches. `coordinate_match_count` records
genome-wide exact matches; `selected_coordinates_unique` records uniqueness
within the preferred primary/non-primary tier.

Five additional continuous HDF5 channels remain undocumented and are not
assigned invented meanings in the parquet. `split_leakage` marks
strand-independent loci spanning archived splits.

See the release manifest for processing provenance, hashes, and schemas.

