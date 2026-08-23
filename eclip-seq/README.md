# Task 6: K562 eCLIP RBP binding

Ten separate binary tasks predict whether an exact 200-nt sequence is an eCLIP
peak or mock-input negative for a K562 RNA-binding protein.

The released HDF5 has nine input channels. The first four are verified strict
A/C/G/T one-hot values and define `sequence`. Channels five through nine are
continuous and undocumented; they remain in the byte-identical HDF5 copies and
are not assigned invented parquet meanings.

All 120,599 unique benchmark sequences have an exact hg38 alignment reported
by the pinned minimap2 invocation. The parquet records:

- minimap2-reported exact-match count;
- primary and non-primary counts;
- reported-hit `coordinates_unique`;
- preferred-tier `selected_coordinates_unique`;
- selected contig class and locus;
- `split_leakage` for strand-independent loci spanning splits.

There are 3,620 rows with multiple reported exact loci and 123 rows ambiguous
inside the preferred tier. These are exact alignments emitted with
`-x sr -N 100 --secondary=yes -p 0 -c`, not a claim of mathematically
exhaustive genome-wide enumeration. No sequence bases or rows are changed.

The exact historical ENCODE manifest, mock-input BAMs, negative generation,
and split seed were not released; row membership/splits are archive-exact.

## Sources and license

- Van Nostrand et al., <https://doi.org/10.1038/nmeth.3810>
- Tang archive 11583224, CC BY 4.0
- ENCODE data-use and attribution policy
