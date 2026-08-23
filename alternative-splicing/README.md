# Task 4: tissue-specific alternative splicing

The task predicts PSI deviations across 56 ordered tissues from two
non-contiguous transcript-oriented inputs:

- `acceptor_sequence`: 300 nt intronic + 100 nt exonic
- `donor_sequence`: 100 nt exonic + 300 nt intronic

`sequence` is the serialized acceptor+donor concatenation; consumers should
prefer the two explicit sequence columns.

## Source splits

- Train: chr4/6/8/10-22/X/Y, 38,028 rows
- Test: chr2/3/5, 11,840 rows
- Initial validation: chr1/7/9, 11,955 rows
- Distributed validation: additionally `nanstd(PSI / 100) > 0.1`, 1,088 rows

Tiny public-source CSV serialization differences are treated as numerical,
not byte, equivalence.

## Target

`label` is a fixed-size 56-value vector of:

```text
logit(tissue PSI) - target_mean_logit
```

`label_mask` is mandatory for missing tissues. Tissue order and the
released-code evaluation contract are pinned in `../task_contracts.json`.
The test evaluation uses `evaluation_included`.

## Coordinates

Exon/intron and acceptor/donor coordinates are zero-based, half-open hg38.
All sequence segments are independently re-extracted during verification.

## Sources and license

- Pinned MTSplice commit `8cef8d202cee5d864786bf5a7610ce8527c6e3cc`
- Ling et al., <https://doi.org/10.1038/s41467-019-14020-5>
- Cheng et al., <https://doi.org/10.1186/s13059-021-02273-7>

