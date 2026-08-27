#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import math
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import (
    assert_h5_equal,
    copy_exact,
    grouped_stratified_splits,
    load_manifest,
    onehot_to_sequences,
    write_parquet,
)


SPLITS = {"train": "train", "valid": "val", "test": "test"}
TARGET_COLUMNS = ["totalRNA_average", "runonRNA_average", "sortseq_average"]


def read_source_sequences(path: Path) -> tuple[list[str], list[str]]:
    names, sequences, current = [], [], []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if current:
                    sequences.append("".join(current)[1:-1])
                    current = []
                names.append(line[1:].strip())
            else:
                current.append(line.strip().upper())
    if current:
        sequences.append("".join(current)[1:-1])
    if len(names) != len(sequences):
        raise AssertionError("INSERT-seq FASTA names and sequences differ")
    return names, sequences


def main() -> None:
    task_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input", type=Path, default=task_root / "input_data" / "insert_dataset.h5"
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=task_root / "processed_data" / "insert_dataset.h5",
    )
    parser.add_argument(
        "--source-table",
        type=Path,
        default=task_root
        / "raw_data"
        / "GSE178230_HV20220110_normalized_WTscreens.txt.gz",
    )
    parser.add_argument(
        "--source-fasta",
        type=Path,
        default=task_root / "raw_data" / "GSE178230_sequence_inread_full.fa.gz",
    )
    parser.add_argument(
        "--source-workbook",
        type=Path,
        default=task_root / "raw_data" / "Supplementary_tables.xlsx",
    )
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    parser.add_argument(
        "--evaluation-parquet",
        type=Path,
        default=task_root / "data-evaluation.parquet",
    )
    args = parser.parse_args()
    contract = load_manifest()["contracts"]["tasks"]["insert-seq"]

    copy_exact(args.input, args.output)
    assert_h5_equal(args.input, args.output)

    source_names, source_sequences = read_source_sequences(args.source_fasta)
    source_table = pd.read_csv(args.source_table, sep="\t")
    provenance = pd.read_excel(
        args.source_workbook,
        sheet_name="Supplementary Table 2",
    )
    if (
        len(source_sequences) != len(source_table)
        or len(source_sequences) != len(provenance)
        or not np.array_equal(
            np.asarray(source_names),
            provenance["unique_id"].astype(str).to_numpy(),
        )
        or not np.array_equal(
            np.asarray(source_sequences),
            provenance["sequence"].astype(str).str.upper().to_numpy(),
        )
    ):
        raise AssertionError(
            "INSERT-seq source FASTA, measurement table, and "
            "Supplementary Table 2 differ"
        )
    source_lookup = {sequence: index for index, sequence in enumerate(source_sequences)}
    if len(source_lookup) != len(source_sequences):
        raise AssertionError("INSERT-seq source sequences are not unique")

    frames = []
    with h5py.File(args.input) as source:
        for source_split, split in SPLITS.items():
            onehot = source[f"X_{source_split}"][:]
            targets = source[f"Y_{source_split}"][:]
            if onehot.shape[1:] != (173, 4) or targets.shape[1] != 3:
                raise AssertionError(f"unexpected INSERT-seq schema for {source_split}")
            sequences = onehot_to_sequences(onehot)
            source_indices = np.array(
                [source_lookup[sequence] for sequence in sequences], dtype=np.int64
            )
            expected_targets = source_table.iloc[source_indices][
                TARGET_COLUMNS
            ].to_numpy(float).astype(np.float32)
            if not np.array_equal(expected_targets, targets, equal_nan=True):
                raise AssertionError(f"INSERT-seq targets differ for {source_split}")
            count = len(targets)
            source_metadata = provenance.iloc[source_indices].reset_index(drop=True)
            coordinates_available = (
                source_metadata[
                    ["chrom", "chromStart", "chromEnd", "strand"]
                ]
                .notna()
                .all(axis=1)
                .to_numpy()
            )
            locus_group_id = source_metadata["name"].astype("string")
            locus_group_id = locus_group_id.fillna(
                pd.Series(
                    [source_names[index] for index in source_indices],
                    dtype="string",
                )
            )
            frames.append(
                pd.DataFrame(
                    {
                        "split": split,
                        "sequence": sequences,
                        "label": np.log(
                            targets[:, 0] + np.float32(1)
                        ),
                        "example_id": [
                            source_names[index] for index in source_indices
                        ],
                        "source_index": source_indices,
                        "raw_total_rna": targets[:, 0],
                        "aux_target_run_on_rna": targets[:, 1],
                        "aux_target_sort_seq": targets[:, 2],
                        "source_category": source_metadata[
                            "category"
                        ].astype("string"),
                        "source_class": source_metadata[
                            "class"
                        ].astype("string"),
                        "source_window": source_metadata[
                            "window"
                        ].astype("string"),
                        "source_barcode": source_metadata[
                            "barcode"
                        ].astype("string"),
                        "locus_group_id": locus_group_id,
                        "chrom": source_metadata["chrom"].astype("string"),
                        "start": pd.array(
                            source_metadata["chromStart"],
                            dtype="Int64",
                        ),
                        "end": pd.array(
                            source_metadata["chromEnd"],
                            dtype="Int64",
                        ),
                        "strand": source_metadata["strand"].astype("string"),
                        "genome_build": pd.array(
                            np.where(
                                coordinates_available,
                                "GRCm38/mm10",
                                None,
                            ),
                            dtype="string",
                        ),
                        "coordinates_available": coordinates_available,
                        "species": "Mus musculus",
                        "cell_type": "mouse embryonic stem cell",
                        "is_synthetic": source_metadata["category"]
                        .eq("randomized_control")
                        .to_numpy(),
                    }
                )
            )

    data = pd.concat(frames, ignore_index=True)
    data["archive_locus_split_leakage"] = (
        data.groupby("locus_group_id")["split"].transform("nunique").gt(1)
    )
    expected_archive_split = pd.Series(
        "train",
        index=provenance.index,
        dtype="string",
    )
    for _, source_class in provenance.groupby(
        "class",
        dropna=False,
        sort=False,
    ):
        source_indices = source_class.index.to_numpy()
        holdout = math.ceil(len(source_indices) / 10)
        expected_archive_split.loc[source_indices[:holdout]] = "test"
        expected_archive_split.loc[
            source_indices[holdout : 2 * holdout]
        ] = "val"
    expected_archive_split.loc[
        provenance["window"].eq("160-333")
    ] = "train"
    assert np.array_equal(
        data["split"].to_numpy(),
        expected_archive_split.iloc[data["source_index"]].to_numpy(),
    )
    coordinate_spans = data.loc[
        data["coordinates_available"],
        "end",
    ].astype(np.int64) - data.loc[
        data["coordinates_available"],
        "start",
    ].astype(np.int64)
    if (
        data["coordinates_available"].sum() != 10_346
        or data["is_synthetic"].sum() != 1_059
        or set(coordinate_spans) != {172, 173}
    ):
        raise AssertionError("INSERT-seq provenance counts differ")
    write_parquet(data, args.parquet)

    corrected = data.copy()
    corrected.insert(1, "archive_split", corrected["split"])
    evaluation_contract = contract["evaluation_view"]
    corrected["split"] = grouped_stratified_splits(
        corrected,
        "locus_group_id",
        ["source_class", "source_window"],
        evaluation_contract["split_fractions"],
        evaluation_contract["seed"],
    )
    if corrected.groupby("locus_group_id")["split"].nunique().max() != 1:
        raise AssertionError("INSERT corrected split leaks locus groups")
    write_parquet(corrected, args.evaluation_parquet)
    if (
        len(data) != 11_417
        or len(pd.read_parquet(args.parquet)) != len(data)
        or len(pd.read_parquet(args.evaluation_parquet)) != len(data)
    ):
        raise AssertionError("INSERT-seq row count mismatch")
    print(f"wrote {len(data):,} archive and corrected evaluation rows")


if __name__ == "__main__":
    main()
