# Parquet schema inventory

Exact Arrow types and nullability are pinned in `output_manifest.json`.

| Task | Columns |
|---|---|
| lentiMPRA | `split`, `sequence`, `label`, `example_id`, `reverse_complement_group_id`, `source_index`, `source_fold`, `cell_line`, `cre_id`, `global_cre_id`, `reverse_complement`, `core_reverse_complement`, `adapter_orientation`, `aux_target_activity_average`, `element_name`, `element_category`, `chrom`, `start`, `end`, `strand`, `genome_build`, `sequence_matches_hg38`, `sequence_edit_distance`, `coordinates_author_assigned`, `cross_cell_split_leakage` |
| ChIP-seq | `split`, `sequence`, `label`, `example_id`, `source_index`, `factor`, `cell_line`, `sequence_group_id`, `source_chrom`, `source_start`, `source_end`, `source_strand`, `source_candidate_count`, `source_coordinates_unique`, `source_peak_accession`, `source_peak_line`, `source_peak_start`, `source_peak_end`, `source_genome_build`, `source_id`, `chrom`, `start`, `end`, `strand`, `liftover_start`, `liftover_end`, `liftover_match_count`, `coordinates_unique`, `selected_coordinates_unique`, `coordinate_resolution`, `coordinates_available`, `hg38_sequence`, `hg38_sequence_matches_source`, `hg38_sequence_edit_distance`, `genome_build`, `split_leakage` |
| CAGI | `split`, `sequence`, `label`, `example_id`, `alt_sequence`, `source_index`, `window_length`, `variant_index`, `regulator`, `source_set`, `cell_line`, `evaluation_included`, `confidence`, `source_chrom`, `source_start`, `source_end`, `source_pos`, `source_ref`, `source_alt`, `source_strand`, `source_genome_build`, `chrom`, `start`, `end`, `pos`, `ref`, `alt`, `strand`, `genome_build`, `liftover_unique`, `liftover_strand`, `allele_transformation`, `hg38_sequence`, `hg38_alt_sequence`, `sequence_matches_hg38` |
| Alternative splicing | `split`, `sequence`, `acceptor_sequence`, `donor_sequence`, `sequence_layout`, `label`, `label_mask`, `example_id`, `source_index`, `chrom`, `start`, `end`, `strand`, `intron_start`, `intron_end`, `exon_id`, `gene_id`, `gene_symbol`, `gene_type`, `genome_build`, `sequence_matches_hg38`, `coordinates_source_provided`, `target_mean_logit`, `target_observed_tissue_count`, `evaluation_included`, acceptor/donor window, coordinate, and junction fields |
| INSERT-seq | `split`, `sequence`, `label`, `example_id`, `source_index`, `raw_total_rna`, `aux_target_run_on_rna`, `aux_target_sort_seq`, `species`, `cell_type`, `is_synthetic` |
| eCLIP | `split`, `sequence`, `label`, `example_id`, `source_index`, `rbp`, `cell_line`, `chrom`, `start`, `end`, `strand`, `coordinate_match_count`, `primary_match_count`, `nonprimary_match_count`, `coordinates_unique`, `selected_coordinates_unique`, `contig_class`, `coordinate_resolution`, `sequence_matches_hg38`, `genome_build`, `locus_group_id`, `split_leakage` |

Auxiliary targets and target-derived evaluation metadata are explicitly
namespaced and excluded from input features by `task_contracts.json`.

