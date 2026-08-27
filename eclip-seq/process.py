#!/usr/bin/env python3
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import (
    assert_h5_equal,
    copy_exact,
    grouped_stratified_splits,
    interval_component_ids,
    load_manifest,
    onehot_to_sequences,
)
from scripts.coordinate_mapping import exact_coordinates, extract_sequence


SPLITS = {"train": "train", "valid": "val", "test": "test"}


def main() -> None:
    task_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=task_root / "input_data")
    parser.add_argument("--output-dir", type=Path, default=task_root / "processed_data")
    parser.add_argument(
        "--genome",
        type=Path,
        default=task_root.parent / "reference_data" / "hg38.fa",
    )
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    parser.add_argument(
        "--evaluation-parquet",
        type=Path,
        default=task_root / "data-evaluation.parquet",
    )
    args = parser.parse_args()
    contract = load_manifest()["contracts"]["tasks"]["eclip-seq"]

    frames = []
    for source in sorted(args.input_dir.glob("*_K562_200.h5")):
        copied = args.output_dir / source.name
        copy_exact(source, copied)
        assert_h5_equal(source, copied)
        rbp = source.stem.removesuffix("_K562_200")
        with h5py.File(source) as handle:
            for source_split, split in SPLITS.items():
                features = handle[f"X_{source_split}"][:]
                labels = handle[f"Y_{source_split}"][:, 0]
                if features.shape[1:] != (9, 200):
                    raise AssertionError(f"unexpected eCLIP shape in {source.name}")
                onehot = features[:, :4, :].transpose(0, 2, 1)
                structure = features[:, 4:9, :]
                if not np.all((onehot == 0) | (onehot == 1)):
                    raise AssertionError(f"non-binary DNA channels in {source.name}")
                if not np.all(onehot.sum(axis=-1) == 1):
                    raise AssertionError(f"invalid DNA channels in {source.name}")
                if (
                    structure.min() < -1.1e-4
                    or structure.max() > 1.0001
                    or np.max(
                        np.abs(
                            structure.astype(np.float64).sum(axis=1) - 1
                        )
                    )
                    > contract["structure_channels"]["maximum_sum_error"]
                ):
                    raise AssertionError(
                        f"invalid structure probabilities in {source.name}"
                    )
                if not np.all((labels == 0) | (labels == 1)):
                    raise AssertionError(f"non-binary labels in {source.name}")
                sequences = onehot_to_sequences(onehot)
                count = len(labels)
                frames.append(
                    pd.DataFrame(
                        {
                            "split": split,
                            "sequence": sequences,
                            "label": labels,
                            "example_id": [
                                f"{rbp}:{split}:{index}" for index in range(count)
                            ],
                            "source_index": np.arange(count, dtype=np.int64),
                            "rbp": rbp,
                            "cell_line": "K562",
                        }
                    )
                )

    data = pd.concat(frames, ignore_index=True)
    recovery = args.output_dir / "coordinate_recovery"
    coordinates = exact_coordinates(
        data["sequence"].drop_duplicates().tolist(),
        args.genome,
        recovery,
        "hg38",
    )
    if coordinates["chrom"].isna().any():
        raise AssertionError("not all eCLIP sequences map exactly to hg38")
    hg38 = Fasta(str(args.genome), as_raw=True, sequence_always_upper=True)
    coordinates["sequence_matches_hg38"] = [
        row.sequence
        == extract_sequence(hg38, row.chrom, row.start, row.end, row.strand)
        for row in coordinates.itertuples(index=False)
    ]
    if not coordinates["sequence_matches_hg38"].all():
        raise AssertionError("selected eCLIP coordinates do not reproduce sequences")
    coordinates["genome_build"] = "GRCh38/hg38"
    coordinates.to_parquet(
        recovery / "coordinates_hg38.parquet",
        index=False,
        compression="zstd",
    )
    data = data.merge(coordinates, on="sequence", validate="many_to_one", sort=False)
    data["locus_group_id"] = [
        f"{rbp}:{chrom}:{start}-{end}"
        for rbp, chrom, start, end in zip(
            data["rbp"], data["chrom"], data["start"], data["end"]
        )
    ]
    data["archive_exact_locus_split_leakage"] = (
        data.groupby("locus_group_id")["split"].transform("nunique").gt(1)
    )
    data["interval_component_id"] = interval_component_ids(
        data,
        "rbp",
        "chrom",
        "start",
        "end",
    )
    data["archive_interval_component_split_leakage"] = (
        data.groupby("interval_component_id")["split"]
        .transform("nunique")
        .gt(1)
    )
    ordered = ["split", "sequence", "label", "example_id"]
    data = data[ordered + [column for column in data if column not in ordered]]
    temporary = args.parquet.with_suffix(args.parquet.suffix + ".tmp")
    data.to_parquet(temporary, index=False, compression="zstd")
    temporary.replace(args.parquet)
    if len(data) != len(pd.read_parquet(args.parquet)):
        raise AssertionError("parquet row count mismatch")

    corrected = data.copy()
    corrected.insert(1, "archive_split", corrected["split"])
    evaluation_contract = contract["evaluation_view"]
    corrected["split"] = grouped_stratified_splits(
        corrected,
        "interval_component_id",
        ["rbp", "label"],
        evaluation_contract["split_fractions"],
        evaluation_contract["seed"],
    )
    if (
        corrected.groupby("interval_component_id")["split"].nunique().max()
        != 1
    ):
        raise AssertionError("eCLIP corrected split leaks interval components")
    corrected_tmp = args.evaluation_parquet.with_suffix(".parquet.tmp")
    corrected.to_parquet(corrected_tmp, index=False, compression="zstd")
    corrected_tmp.replace(args.evaluation_parquet)
    print(
        f"wrote {len(data):,} archive and corrected evaluation rows"
    )


if __name__ == "__main__":
    main()
