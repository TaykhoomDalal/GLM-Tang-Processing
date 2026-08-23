# Processed-value verification

```bash
python scripts/verify_sources.py
python scripts/verify_outputs.py
```

`verify_outputs.py` first requires every output hash and complete Arrow/HDF5
schema to match `output_manifest.json`, then independently checks:

| Task | Verification |
|---|---|
| lentiMPRA | Global row order, fold membership, one-hot inputs, labels, `y_avg`, repacked HDF5 values, Table S3 coordinates, and hg38 comparison fields. |
| ChIP-seq | Global HDF5 order, labels, published factor/DNase BED membership, exact peak-centered hg19 windows, strict center liftover, and hg38 sequences. |
| CAGI | All five model window lengths, TSV labels/confidence, hg19 and hg38 sequences/alleles, 18,442-row filtering, 5,056-row default subset, and 4,096-nt one-hot output. |
| Alternative splicing | Archived split order, 56-value target/mask, target mean, independent hg38 segment extraction, one-hot arrays, and HDF5 logits/delta-logits. |
| INSERT-seq | Byte-identical HDF5 copy, row order, sequences, raw assay values, auxiliary targets, and `log1p` benchmark label. |
| eCLIP | Byte-identical HDF5 copies, global row order, sequences, labels, and selected hg38 coordinate extraction. |

For CAGI and alternative splicing, no external final processed HDF5 was
released. Verification therefore reconstructs expectations from immutable
TSV/CSV inputs and pinned references rather than claiming an unavailable
external file hash.

The CAGI notebook's unsorted `os.listdir()` order is not recoverable. This
repository pins Tang archive-member order and stable `example_id` values.

