# Reproduction boundaries and resolved issues

## Terminology

- **Archive-exact:** preserves Tang's published processed input, row order,
  split, and target.
- **Raw-source reconstruction:** independently derives those values from a
  pinned public source.
- **Derived annotation:** adds coordinates or assembly-normalized sequence
  without replacing the archive-exact input.

## lentiMPRA

Tang did not release the Table S3/S6-to-HDF5 producer. The fold HDF5 files are
therefore the archive-exact boundary. The processor exactly repacks folds
1-8/9/10 and attaches Table S3 metadata. This released split is approximately
80/10/10, although the paper Methods text says 70/10/20.

## ChIP-seq

Majdandzic Supplementary Table S1 supplies all ten factor peak files and
GM12878 DNase file `ENCFF235KUD`. Every archived positive and negative sequence
is tied to its published BED candidate before strict source-center liftover.
The unpublished overlap/downsampling/split seed is not reconstructed; those
properties remain archive-exact.

## CAGI

The processor reproduces the notebook's 18,442-row reference filter and emits
every sequence length used by the released model notebooks: 230, 512, 998,
4,096, and 5,994 nt. The default view is the official 5,056-row, 230-nt paper
subset. Historical unsorted filesystem order is unavailable; archive-member
order is pinned.

## Alternative splicing

The public MTSplice source reconstructs train/test membership exactly. The
distributed validation file additionally applies
`nanstd(PSI / 100) > 0.1`, producing 1,088 rows from the 11,955-row chromosome
split. Tiny decimal-serialization differences mean a rebuilt CSV is
numerically equivalent rather than byte-identical. Targets and sequences are
independently reconstructed from the archived split CSVs and hg38.

The model consumes two non-contiguous 400-nt inputs. They are exposed
separately, with a fixed 56-value target and observation mask.

## INSERT-seq

The 11,417 archived rows map uniquely to public GEO source rows, but the
16,461-to-11,417 selection and split seed are unavailable. All three assay
values match after explicit float32 conversion. `label` is
`log1p(totalRNA_average)`, matching the released model code.

## eCLIP

The exact historical ENCODE manifest and five auxiliary channel meanings are
unavailable. The first four channels are verified A/C/G/T one-hot inputs and
remain archive-exact. Coordinates are derived exact hg38 matches with both
global and preferred-tier ambiguity counts.

