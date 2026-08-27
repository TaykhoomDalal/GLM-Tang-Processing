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
README.md
LICENSE
NOTICE.md
environment.yml
environment-lock-linux-64.txt
manifest.json
scripts/
lenti-mpra/
chip-seq/
cagi-variant-effect/
alternative-splicing/
insert-seq/
eclip-seq/
```

Each task owns its processor, documentation, model-ready Parquet, and Hugging
Face card template. Shared download, verification, orchestration, and release
packaging stay under `scripts/`. Task-specific limitations live with their
task rather than in additional cross-cutting sidecars.

## Data conventions

- `sequence` is the exact benchmark input, never a silent assembly-normalized
  replacement.
- Paired or non-contiguous inputs retain explicit component columns and document
  any serialized `sequence` layout.
- `label` is the declared primary model/evaluation target. Historical training
  targets that differ from the authoritative evaluator use explicit auxiliary
  names and are excluded from features.
- `example_id` is a stable row identifier. Strata, leakage groups, and
  bootstrap units are separate declarations.
- hg38 derivatives use explicit names such as `hg38_sequence`.
- `chrom`, `start`, and `end` are zero-based, half-open hg38 coordinates.
- Source-assembly values use `source_*` names and an explicit build.
- Generated data are never hand edited. Downloads are checksum validated with
  explicit timeouts and bounded retries; generated files and HF staging use
  temporary siblings followed by atomic replacement.
- Every departure from first-principles reconstruction or a paper description
  is explicit in the relevant task README.

Target transforms, metrics, tissue order, masks, selectors, grouping IDs, and
CAGI configurations are documented in the task READMEs and checked
automatically by the repository verifier.

ChIP-seq, INSERT-seq, and eCLIP publish explicit `archive` and `corrected`
configs. Archive views preserve distributed row identity and partitions;
corrected views use deterministic grouped splits and retain `archive_split`
for traceability.

## Outputs

```text
lenti-mpra/data.parquet
chip-seq/data.parquet
chip-seq/data-evaluation.parquet
cagi-variant-effect/data.parquet          # official 5,056-row, 230-nt view
cagi-variant-effect/data-{230,512,998,4096,5994}-all.parquet
cagi-variant-effect/data-assay.parquet    # 5,061 full GEO assay constructs
alternative-splicing/data.parquet
insert-seq/data.parquet
insert-seq/data-evaluation.parquet
eclip-seq/data.parquet
eclip-seq/data-evaluation.parquet
```

Downloaded and generated datasets are gitignored. Output hashes, sizes, row
counts, and Arrow/HDF5 schemas, plus hashes and sizes for every required
processing intermediate, are pinned in [manifest.json](manifest.json). The
download and verification scripts consume these records.

## Pinned sources

| Use | Version / URL | Checksum or accession |
|---|---|---|
| Tang benchmark inputs | Zenodo [11583224](https://doi.org/10.5281/zenodo.11583224), 2024-06-11 | MD5 `d638cc27d988f2fbdb94851262e22ccd` |
| hg19 reference | [UCSC hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz) | MD5 `806c02398f5ac5da8ffd6da2d1d5d1a9` |
| hg38 reference | [UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz) | MD5 `1c9dcaddfa41027f17cd8f7a82c7293b` |
| hg19-to-hg38 liftover | [UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) | MD5 `35887f73fe5e2231656504d1f6430900` |
| lentiMPRA design | Agarwal et al. Zenodo [10558183](https://doi.org/10.5281/zenodo.10558183), Tables S3/S6 | MD5 `513cb7678f4ae31634e501c6bcd10474`, `cf9fdf589d60f1d85244e9cd06aa8ae2` |
| ChIP-seq archive | GradientCorrection Zenodo [7011631](https://doi.org/10.5281/zenodo.7011631) | MD5 `dee49db53a610b52cc55d449d1bb51a9` |
| ChIP-seq peaks | Majdandzic Table S1 and pinned ENCODE BEDs | Accessions, experiments, paths, and MD5s in `manifest.json` |
| CAGI assay | GEO [GSE126550](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126550) | GSM3604135, GSM3604144, GSM3604148, GSM3604152 |
| ASCOT/MTSplice | [`gagneurlab/mtsplice` commit `8cef8d2`](https://github.com/gagneurlab/mtsplice/tree/8cef8d202cee5d864786bf5a7610ce8527c6e3cc/data) | PSI, evaluator target, and prediction-artifact hashes in `manifest.json` |
| INSERT-seq | GEO [GSE178230](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178230) and Vlaming Supplementary Table 2 | Measurement, FASTA, and workbook hashes in `manifest.json` |
| eCLIP | [ENCODE K562 eCLIP](https://www.encodeproject.org/) | Historical file manifest unavailable; Tang HDF5 is authoritative |

Tang's archive is CC BY 4.0 and its code is MIT. Task READMEs and
[NOTICE.md](NOTICE.md) record task-specific terms and attribution.

## Fresh standalone build

The audited lock targets Linux x86-64 (`linux-64`). A fresh build downloads
about 4 GB, expands to roughly 18 GB, and should be given at least 35 GB of free
disk for verified temporary outputs. Allow at least 16 GB RAM (32 GB
recommended), local SSD/NVMe storage, and 8 or more CPU threads; minimap2 uses
up to 16 threads.

Approximate Linux workstation timings with local NVMe storage are:

| Step | Typical runtime |
|---|---:|
| Create the locked environment | 5–15 minutes |
| Verify cached sources | 10–20 seconds |
| Verify all outputs and invariants | 7–10 minutes |
| Build the ~200 MB HF staging payload, including verification | 8–10 minutes |
| Complete cached-source `run_all.sh` | 15–30 minutes |

The measured output verifier peaked near 2.5 GB RSS, but 16 GB remains the
minimum operating assumption for rebuilding minimap2 indexes and task
intermediates. Initial download time is network dependent.

```bash
bash scripts/create_environment.sh --locked --dry-run glm-tang-processing
bash scripts/create_environment.sh --locked glm-tang-processing
bash scripts/run_all.sh glm-tang-processing
```

The dry run validates the explicit-lock syntax and asks Mamba to parse the full
Conda-only transaction, including `pyfaidx`, without creating or changing an
environment.

For a portable solve from the direct dependency pins rather than the audited
Linux package URLs:

```bash
bash scripts/create_environment.sh glm-tang-processing
```

`--locked` first builds and validates a separate candidate prefix, including
Python imports plus `minimap2` and `liftOver`. Only that validated candidate is
cloned to the requested name; an existing environment is not removed before
candidate validation.
If the final clone fails, the candidate is retained and its path is printed.
Allow temporary disk space for two environment prefixes during this operation.

`run_all.sh` downloads and verifies all pinned inputs, processes every task,
and verifies all output hashes, schemas, row order, source values, targets,
coordinates, and sequence invariants.

`scripts/build_manifest.py` recursively compares every processing-owned file or
symlink with explicit output and intermediate allowlists, requires every named
artifact as a regular file, and runs source plus semantic output/intermediate
verification against a candidate manifest before atomically replacing
`manifest.json`.

## Verification and scientific boundaries

```bash
mamba run --name glm-tang-processing python scripts/verify_sources.py
mamba run --name glm-tang-processing python scripts/verify_outputs.py
```

`verify_outputs.py` first checks every processing-owned output hash and complete
Arrow/HDF5 schema, then independently checks:

| Task | Independent checks |
|---|---|
| lentiMPRA | Row/fold order, one-hot inputs, labels, Tang `y_avg`, Table S6 activity/affine transforms, HDF5 repacking, Table S3 coordinates, and hg38 comparisons |
| ChIP-seq | HDF5 order/labels, distinct coordinate versus BED-record multiplicity, negative/positive-peak contamination, interval components, corrected leakage-free split, strict liftover, and hg38 sequences |
| CAGI | Historical model windows plus full assay-oriented GEO constructs, focal substitutions, insert alignments, TSV targets/confidence, liftover, official subset, and notebook one-hot arrays |
| Alternative splicing | Tang archive target, evaluator-compatible target and pinned prediction metrics, masks, per-row arm layout, hg38 extraction, one-hot arrays, and Tang HDF5 logits |
| INSERT-seq | Byte-identical HDF5 copy, bit-exact float32 evaluator labels, recovered archive split rule, Supplementary Table 2 provenance, and grouped class/window-stratified split |
| eCLIP | Byte-identical HDF5 copies, NeuralBinder structure-channel semantics/sums, row order, interval components, corrected leakage-free split, and selected hg38 extraction |

Terminology used throughout the task READMEs:

- **Archive-exact:** preserves Tang's processed input, row order, split, and
  target.
- **Raw-source reconstruction:** independently derives values from a pinned
  public source.
- **Derived annotation:** adds coordinates or an assembly-normalized sequence
  without replacing the archive-exact input.

Canonical `sequence` values are never replaced by hg38 annotations. The
quantified impact is:

| Task | Missing hg38 coordinates | Benchmark input versus hg38 derivative | Ambiguity / limitation |
|---|---:|---:|---|
| lentiMPRA | 0 | 1,164 / 639,180 differ; 2,040 total core edits | Table S3 locus is author-assigned, not a uniqueness claim |
| ChIP-seq | 30 / 374,616 | 1,374 mapped rows differ; 3,743 edits, maximum 50 | 565 rows have multiple source-BED candidates |
| CAGI paper-230 | 0 / 5,056 | 0 differ | All official variants lift uniquely |
| CAGI all-loci | 0 / 18,442 | 1,773 MSMB rows reverse-complement on hg38 | All variants lift uniquely |
| CAGI assay constructs | Not a single genomic window | Full reporter inserts | PKLR is reverse-complement oriented; SORT1 has two template/reference mismatches; 5 boundary variants are assay-only |
| Alternative splicing | 0 | 0 differ | ASCOT supplies coordinates |
| INSERT-seq | 1,071 / 11,417 source loci unavailable | No hg38 derivative | 10,346 source-provided mm10 loci; only 1,059 randomized controls are synthetic |
| eCLIP | 0 | 0 differ | 3,620 rows have multiple minimap2-reported exact loci; 123 remain preferred-tier ambiguous; counts are not exhaustive enumeration |

## Hugging Face release

From a committed processing revision with a clean worktree:

```bash
mamba run --name glm-tang-processing python scripts/build_hf_release.py \
  --output /path/to/disposable-staging/GLM-Tang
```

The builder verifies the processing outputs, creates physical
train/validation/test shards where applicable, and copies the curated cards.
Every release Parquet source is copied into a private verified snapshot first;
both the repository source and snapshot copy must match the size and SHA-256
recorded in the processing manifest. Shards and final CAGI copies are built
only from that snapshot, so concurrent regeneration cannot mix verified and
later source bytes.
The Hugging Face payload is cards plus Parquet files only: processing manifests
remain in this repository and no Hugging Face manifest is written. The builder
requires a nonexistent disposable output path, validates a fresh exact-allowlist
staging tree, and publishes it with one final Linux `renameat2(RENAME_NOREPLACE)`
operation. An interruption before that rename leaves the requested path absent;
after it, the complete payload is present. A target created concurrently is
never replaced, and platforms or filesystems without atomic no-replace support
are rejected rather than using an unsafe fallback. The builder does not upload.

A build is accepted only from a clean processing worktree at `HEAD`. The builder
uses the full commit hash internally to detect a change during verification and
reads manifest and card bytes directly from that clean Git object, but does not
embed the hash in dataset cards. Cards instead use stable `main`-tree, task
documentation, and processing-manifest links, so processing-only fixes do not
require card rewrites.

## Citation and license

Tang Z, Somia N, Yu Y, Koo PK. *Genome Biology* 26, 203 (2025).
<https://doi.org/10.1186/s13059-025-03674-8>

Processing code is MIT licensed. Dataset terms are summarized in
[NOTICE.md](NOTICE.md).
