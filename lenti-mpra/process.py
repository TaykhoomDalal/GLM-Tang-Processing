#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import edit_distance, onehot_to_sequences
from scripts.coordinate_mapping import extract_sequence


FOLDS = {"train": range(1, 9), "val": (9,), "test": (10,)}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
FORWARD_ADAPTER = "AGGACCGGATCAACT"
DESIGN_SHEETS = {
    "HepG2": ("HepG2 large-scale", 4),
    "K562": ("K562 large-scale", 2),
}


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def stable_id(prefix: str, sequence: str) -> str:
    digest = hashlib.sha1(sequence.encode()).hexdigest()[:16]
    return f"{prefix}:{digest}"


def design_metadata(workbook, cell_line: str) -> dict[str, dict]:
    sheet_name, header_row = DESIGN_SHEETS[cell_line]
    rows = workbook[sheet_name].iter_rows(min_row=header_row, values_only=True)
    headers = next(rows)
    sequence_column = headers.index(
        "230nt sequence (15nt 5' adaptor - 200nt element - 15nt 3' adaptor)"
    )
    lookup = {}
    ambiguous = set()
    for row in rows:
        sequence = row[sequence_column]
        if not sequence:
            continue
        metadata = dict(zip(headers, row))
        if sequence in lookup and lookup[sequence] != metadata:
            ambiguous.add(sequence)
        else:
            lookup[sequence] = metadata
    for sequence in ambiguous:
        lookup[sequence] = None
    return lookup


def activity_metadata(workbook, cell_line: str) -> dict[str, dict]:
    sheet = workbook[f"Fold assignment, {cell_line}"]
    rows = sheet.iter_rows(values_only=True)
    headers = next(rows)
    if headers != (
        "Fold",
        "Sequence ID",
        "Observed log2(RNA/DNA)",
    ):
        raise AssertionError(f"{cell_line}: unexpected Table S6 columns")
    lookup = {}
    for fold, name, activity in rows:
        if name in lookup:
            raise AssertionError(f"{cell_line}: duplicate Table S6 name {name}")
        lookup[name] = {
            "fold": int(fold),
            "activity": float(activity),
        }
    return lookup


def flipped_strand(strand: str) -> str:
    return "-" if strand == "+" else "+"


def process_cell(
    source: Path,
    output: Path,
    design: dict[str, dict],
    activity: dict[str, dict],
    hg38: Fasta,
) -> pd.DataFrame:
    rows = []
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(output.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    with h5py.File(source) as src, h5py.File(temporary, "w") as dst:
        cell_line = source.stem.removeprefix("lentiMPRA_")
        for split, folds in FOLDS.items():
            onehot = np.vstack(
                [src[f"{fold}_x"][:] for fold in folds]
            ).astype(np.float32)
            labels = np.concatenate([src[f"{fold}_y"][:] for fold in folds])[:, None]
            sequences = onehot_to_sequences(onehot)
            h5_split = "valid" if split == "val" else split
            dst.create_dataset(f"onehot_{h5_split}", data=onehot)
            dst.create_dataset(
                f"seq_{h5_split}",
                data=sequences.astype(object),
                dtype=h5py.string_dtype("utf-8"),
            )
            dst.create_dataset(f"y_{h5_split}", data=labels)

            offset = 0
            for fold in folds:
                count = len(src[f"{fold}_y"])
                fold_sequences = sequences[offset : offset + count]
                fold_labels = src[f"{fold}_y"][:]
                fold_average = src[f"{fold}_y_avg"][:]
                reverse_sequences = [
                    reverse_complement(seq) for seq in fold_sequences
                ]
                canonical_sequences = [
                    min(seq, reverse) for seq, reverse in zip(
                        fold_sequences, reverse_sequences
                    )
                ]
                cores = [sequence[15:215] for sequence in fold_sequences]
                canonical_cores = [
                    min(core, reverse_complement(core)) for core in cores
                ]
                table_sequences = [
                    sequence if sequence in design else reverse
                    for sequence, reverse in zip(fold_sequences, reverse_sequences)
                ]
                if not all(
                    design.get(sequence) is not None
                    for sequence in table_sequences
                ):
                    raise AssertionError(f"{cell_line} sequences missing from Table S3")
                metadata = [design[sequence] for sequence in table_sequences]
                activity_names = [
                    row["name"].removesuffix("_Reversed:")
                    for row in metadata
                ]
                if not all(
                    name in activity and activity[name]["fold"] == fold
                    for name in activity_names
                ):
                    raise AssertionError(
                        f"{cell_line} fold {fold}: sequences missing from Table S6"
                    )
                raw_activity = [
                    activity[name]["activity"] for name in activity_names
                ]
                table_reversed = [
                    sequence != table_sequence
                    for sequence, table_sequence in zip(
                        fold_sequences, table_sequences
                    )
                ]
                strands = [
                    (
                        flipped_strand(row["str.hg38"])
                        if reversed_
                        else row["str.hg38"]
                    )
                    for row, reversed_ in zip(metadata, table_reversed)
                ]
                genomic_sequences = [
                    extract_sequence(
                        hg38,
                        row["chr.hg38"],
                        int(row["start.hg38"]),
                        int(row["stop.hg38"]),
                        strand,
                    )
                    for row, strand in zip(metadata, strands)
                ]
                sequence_matches_hg38 = [
                    core == genomic
                    for core, genomic in zip(cores, genomic_sequences)
                ]
                sequence_edit_distance = [
                    edit_distance(core, genomic)
                    for core, genomic in zip(cores, genomic_sequences)
                ]
                rows.append(
                    pd.DataFrame(
                        {
                            "split": split,
                            "sequence": fold_sequences,
                            "label": fold_labels,
                            "example_id": [
                                f"{cell_line}:{fold}:{index}"
                                for index in range(count)
                            ],
                            "reverse_complement_group_id": [
                                stable_id(f"{cell_line}:rc", sequence)
                                for sequence in canonical_sequences
                            ],
                            "source_index": np.arange(count, dtype=np.int64),
                            "source_fold": np.full(count, fold, dtype=np.int8),
                            "cell_line": cell_line,
                            "cre_id": [
                                stable_id(f"{cell_line}:cre", core)
                                for core in canonical_cores
                            ],
                            "global_cre_id": [
                                stable_id("cre", core)
                                for core in canonical_cores
                            ],
                            "reverse_complement": [
                                sequence != canonical
                                for sequence, canonical in zip(
                                    fold_sequences, canonical_sequences
                                )
                            ],
                            "core_reverse_complement": [
                                core != canonical
                                for core, canonical in zip(cores, canonical_cores)
                            ],
                            "adapter_orientation": [
                                "forward"
                                if sequence.startswith(FORWARD_ADAPTER)
                                else "reverse"
                                for sequence in fold_sequences
                            ],
                            "aux_target_tang_normalized_activity_average": (
                                fold_average
                            ),
                            "aux_target_table_s6_observed_log2_rna_dna": (
                                raw_activity
                            ),
                            "element_name": [row["name"] for row in metadata],
                            "element_category": [row["category"] for row in metadata],
                            "chrom": [row["chr.hg38"] for row in metadata],
                            "start": np.array(
                                [row["start.hg38"] for row in metadata],
                                dtype=np.int64,
                            ),
                            "end": np.array(
                                [row["stop.hg38"] for row in metadata],
                                dtype=np.int64,
                            ),
                            "strand": strands,
                            "genome_build": "GRCh38/hg38",
                            "sequence_matches_hg38": sequence_matches_hg38,
                            "sequence_edit_distance": sequence_edit_distance,
                            "coordinates_author_assigned": True,
                        }
                    )
                )
                offset += count

            if not np.array_equal(dst[f"onehot_{h5_split}"][:], onehot):
                raise AssertionError(f"{cell_line} {split} one-hot mismatch")
            if not np.array_equal(dst[f"y_{h5_split}"][:], labels):
                raise AssertionError(f"{cell_line} {split} label mismatch")
            written = dst[f"seq_{h5_split}"][:].astype(str)
            if not np.array_equal(written, sequences):
                raise AssertionError(f"{cell_line} {split} sequence mismatch")
    temporary.replace(output)
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    task_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=task_root / "input_data")
    parser.add_argument("--output-dir", type=Path, default=task_root / "processed_data")
    parser.add_argument(
        "--design-table",
        type=Path,
        default=task_root / "raw_data" / "Table S3 - large-scale lib design.xlsx",
    )
    parser.add_argument(
        "--activity-table",
        type=Path,
        default=task_root
        / "raw_data"
        / "Table S6 - folds and performance.xlsx",
    )
    parser.add_argument(
        "--genome",
        type=Path,
        default=task_root.parent / "reference_data" / "hg38.fa",
    )
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    args = parser.parse_args()

    workbook = load_workbook(args.design_table, read_only=True, data_only=True)
    activity_workbook = load_workbook(
        args.activity_table,
        read_only=True,
        data_only=True,
    )
    hg38 = Fasta(str(args.genome), as_raw=True, sequence_always_upper=True)
    frames = []
    for cell_line in ("HepG2", "K562"):
        source = args.input_dir / f"lentiMPRA_{cell_line}.h5"
        frames.append(
            process_cell(
                source,
                args.output_dir / f"{cell_line}_data.h5",
                design_metadata(workbook, cell_line),
                activity_metadata(activity_workbook, cell_line),
                hg38,
            )
        )
    data = pd.concat(frames, ignore_index=True)
    data["cross_cell_split_leakage"] = (
        data.groupby("global_cre_id")["split"].transform("nunique").gt(1)
    )
    args.parquet.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.parquet.with_suffix(args.parquet.suffix + ".tmp")
    data.to_parquet(temporary, index=False, compression="zstd")
    temporary.replace(args.parquet)

    expected = 0
    for cell in ("HepG2", "K562"):
        with h5py.File(args.input_dir / f"lentiMPRA_{cell}.h5") as source:
            expected += sum(len(source[f"{fold}_y"]) for fold in range(1, 11))
    if len(pd.read_parquet(args.parquet)) != expected:
        raise AssertionError("parquet row count mismatch")
    print(f"wrote {len(data):,} rows to {args.parquet}")


if __name__ == "__main__":
    main()
