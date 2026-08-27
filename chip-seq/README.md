# Task 2: GM12878 ChIP-seq binding

Ten separate binary tasks predict whether an exact 200-nt sequence is centered
on a factor-specific ChIP-seq peak or a GM12878 DNase hotspot negative.

## Published source files

The `contracts.tasks.chip-seq.peak_sources` entry in `../manifest.json` pins
the ten factor peak files from Majdandzic Supplementary Table S1 and DNase
file `ENCFF235KUD`; their MD5s live in the same manifest's `sources` section.
Every one of the 187,308 positive and 187,308 negative rows matches at least
one exact source-BED candidate.

The selected source locus is recorded with its accession, BED line, original
peak interval, coordinate count, BED-record count, and uniqueness. All
candidates are retained in
`processed_data/coordinate_recovery/source_candidates.parquet`.
There are 565 rows with multiple published source-BED records, but those
records collapse to one coordinate tuple in every case; coordinate uniqueness
is therefore true for all rows.

The historical peak-overlap, negative-downsampling, and split seeds were not
released. `data.parquet` is therefore the explicit archive view with membership
and partitions unchanged.

`data-evaluation.parquet` is the corrected view. It excludes 752 negative rows
whose 200-nt interval overlaps any pinned factor-specific positive peak by at
least one base, without relabeling them. Same-factor source intervals are
grouped into connected components under at least 1 bp overlap and assigned
wholly to one deterministic 70/10/20 split, stratified by factor and label.
The result has 373,864 rows and zero cross-split interval overlap.
The threshold is one base because any shared genomic base duplicates input
sequence content across partitions; transitive overlaps stay in one component.

## hg38 annotation

The exact archived benchmark input always remains `sequence`. Its selected
hg19 source center is lifted at strict `minMatch=0.95`; the resulting
200-nt derivative is nullable `hg38_sequence`.

- 374,586 rows have a strict unique center liftover.
- 30 rows remain unresolved and have null hg38 fields.
- 1,374 mapped benchmark sequences differ from the hg38 derivative, totaling
  3,743 edit operations with a maximum row distance of 50.
- Archive exact-sequence grouping marks 272 rows, while interval-connected
  components mark 3,384 rows in 1,651 components spanning archive splits.

No relaxed or genome-wide fallback is used to replace benchmark inputs.

## Output

`data.parquet` contains source provenance, strict center-liftover metadata,
nullable hg38 sequence comparison fields, and stable example/group IDs.
Exact columns/types are pinned under `outputs` in `../manifest.json`.

The coordinate-recovery intermediate keeps the original 200-nt hg19 window in
`source_window_start`/`source_window_end`, separately from the two-base
liftover anchor in `source_center_start`/`source_center_end` and the lifted
anchor in `liftover_start`/`liftover_end`. The final Parquet's existing source
and hg38 coordinates are unchanged.

## Sources and license

- Majdandzic et al., <https://doi.org/10.1186/s13059-023-02956-3>
- GradientCorrection Zenodo 7011631, CC BY 4.0
- Tang archive 11583224, CC BY 4.0
- ENCODE data-use and attribution policy
