# GLM-Tang benchmark processing

This repository creates archive-faithful, model-ready Parquet releases for the
six tasks in Tang et al., *Evaluating the representational power of
pre-trained DNA language models for regulatory genomics*.

It preserves the exact published benchmark inputs and targets wherever Tang's
archive supplies them, reconstructs notebook-defined transformations from
pinned public sources, and stores hg38-normalized sequences only in explicitly
named derived columns.

Several upstream construction pipelines were not released. Those tasks are
identified as archive-exact repackaging rather than first-principles raw-read
reproduction.

## Repository layout

```text
lenti-mpra/
chip-seq/
cagi-variant-effect/
alternative-splicing/
insert-seq/
eclip-seq/
scripts/
|-- download_data.py
|-- run_all.sh
|-- verify_sources.py
|-- verify_outputs.py
|-- build_output_manifest.py
`-- build_hf_release.py
```

Each task owns its processor, documentation, model-ready Parquet, and Hugging
Face card template. Shared download, verification, orchestration, and release
packaging stay under `scripts/`.

## Model-facing convention

- `sequence` is the exact benchmark input, never a silent assembly-normalized
  replacement.
- `label` is the target transformation consumed by the released training code.
- `example_id` is a stable row identifier.
- hg38 derivatives use explicit names such as `hg38_sequence`.
- `chrom`, `start`, and `end` are zero-based, half-open hg38 coordinates.
- Source-assembly values use `source_*` names and an explicit build.

The complete target transforms, metrics, tissue order, masks, and task configs
are machine-readable in [task_contracts.json](task_contracts.json).

## Outputs

```text
lenti-mpra/data.parquet
chip-seq/data.parquet
cagi-variant-effect/data.parquet          # official 5,056-row, 230-nt view
cagi-variant-effect/data-{230,512,998,4096,5994}-all.parquet
alternative-splicing/data.parquet
insert-seq/data.parquet
eclip-seq/data.parquet
```

Downloaded and generated datasets are gitignored. Their expected hashes,
sizes, row counts, and Arrow/HDF5 schemas are pinned in
[output_manifest.json](output_manifest.json).

## Fresh standalone build

Linux, Bash, Mamba, approximately 25 GB free disk, and enough memory to map
short sequences against the human reference are required.

```bash
bash scripts/create_environment.sh
mamba activate glm-tang-processing
bash scripts/run_all.sh
```

For the exact audited Linux solve:

```bash
bash scripts/create_environment.sh --locked
```

`run_all.sh` downloads and verifies all pinned inputs, processes every task,
and verifies all output hashes, schemas, row order, source values, targets,
coordinates, and sequence invariants.

## Hugging Face release

After checking out a committed processing revision:

```bash
python scripts/build_hf_release.py \
  --output /path/to/HF-Datasets/GLM-Tang
```

The builder verifies the processing outputs, creates physical
train/validation/test shards where applicable, copies the curated cards, and
writes a release manifest containing the processing commit and file hashes.
It does not push.

## Documentation

- [DATA_SOURCES.md](DATA_SOURCES.md): pinned sources and versions
- [COLUMN_SCHEMA.md](COLUMN_SCHEMA.md): final Parquet columns
- [VALUE_MATCH.md](VALUE_MATCH.md): independent verification boundary
- [HG38_IMPACT.md](HG38_IMPACT.md): quantified assembly normalization impact
- [REPRODUCTION_ISSUES.md](REPRODUCTION_ISSUES.md): unresolved upstream gaps

## Citation and license

Tang Z, Somia N, Yu Y, Koo PK. *Genome Biology* 26, 203 (2025).
<https://doi.org/10.1186/s13059-025-03674-8>

Processing code is MIT licensed. Dataset terms are summarized in
[NOTICE.md](NOTICE.md).
