# Task 6: K562 eCLIP RBP binding

Ten separate binary tasks predict whether an exact 200-nt sequence is an eCLIP
peak or mock-input negative for a K562 RNA-binding protein.

The released HDF5 has nine input channels. The first four are verified strict
A/C/G/T one-hot values and define `sequence`. NeuralBinder source identifies
channels five through nine as paired, hairpin-loop, internal-loop, multiloop,
and external-loop probabilities, generated with NumPy seed 247. They sum to
one per position within `5.22e-8`; a minimum of `-1e-4` is retained source
subtraction precision. The byte-identical HDF5 copies preserve these channels.
They are not duplicated into Parquet because five 200-value vectors per row
would materially bloat the model-ready release.

All 120,599 unique benchmark sequences have an exact hg38 alignment reported
by the pinned minimap2 invocation. The parquet records:

- minimap2-reported exact-match count;
- primary and non-primary counts;
- reported-hit `coordinates_unique`;
- preferred-tier `selected_coordinates_unique`;
- selected contig class and locus;
- archive exact-locus and interval-component split-leakage flags.

There are 3,620 rows with multiple reported exact loci and 123 rows ambiguous
inside the preferred tier. These are exact alignments emitted with
`-x sr -N 100 --secondary=yes -p 0 -c`, not a claim of mathematically
exhaustive genome-wide enumeration. No sequence bases or rows are changed.

The exact historical ENCODE manifest and mock-input BAMs were not released;
row membership is archive-exact. `data.parquet` preserves the archive split,
which has 4,939 per-RBP interval components spanning partitions and 11,597
affected rows.

`data-evaluation.parquet` assigns each connected component of selected
intervals overlapping by at least one base wholly to a deterministic
label-stratified 70/10/20 split. It retains all 124,447 rows (87,112 train,
12,444 validation, 24,891 test) and has zero cross-split selected-interval
overlap. One base is the threshold because any shared base duplicates sequence
content; transitive overlaps remain in one component.

## Sources and license

- Van Nostrand et al., <https://doi.org/10.1038/nmeth.3810>
- NeuralBinder (`p-anand/neuralbinder`) dataset and structure generator
- Tang archive 11583224, CC BY 4.0
- ENCODE data-use and attribution policy
