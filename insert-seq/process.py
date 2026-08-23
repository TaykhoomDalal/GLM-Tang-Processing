#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import assert_h5_equal, copy_exact, onehot_to_sequences, write_parquet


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
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    args = parser.parse_args()

    copy_exact(args.input, args.output)
    assert_h5_equal(args.input, args.output)

    source_names, source_sequences = read_source_sequences(args.source_fasta)
    source_table = pd.read_csv(args.source_table, sep="\t")
    if len(source_sequences) != len(source_table):
        raise AssertionError("INSERT-seq source FASTA and table row counts differ")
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
            frames.append(
                pd.DataFrame(
                    {
                        "split": split,
                        "sequence": sequences,
                        "label": np.log1p(targets[:, 0]).astype(np.float32),
                        "example_id": [
                            source_names[index] for index in source_indices
                        ],
                        "source_index": source_indices,
                        "raw_total_rna": targets[:, 0],
                        "aux_target_run_on_rna": targets[:, 1],
                        "aux_target_sort_seq": targets[:, 2],
                        "species": "Mus musculus",
                        "cell_type": "mouse embryonic stem cell",
                        "is_synthetic": True,
                    }
                )
            )

    data = pd.concat(frames, ignore_index=True)
    write_parquet(data, args.parquet)
    if len(data) != 11_417 or len(pd.read_parquet(args.parquet)) != len(data):
        raise AssertionError("INSERT-seq row count mismatch")
    print(f"wrote {len(data):,} rows to {args.parquet}")


if __name__ == "__main__":
    main()
