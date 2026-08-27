#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import hashlib
import sys
import zipfile
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import (
    assert_h5_equal,
    chip_peak_sources,
    copy_exact,
    edit_distance,
    grouped_stratified_splits,
    interval_component_ids,
    load_manifest,
    onehot_to_sequences,
)
from scripts.coordinate_mapping import (
    chromosome_key,
    extract_sequence,
    liftover_centers,
    reverse_complement,
)


SPLITS = {"train": "train", "valid": "val", "test": "test"}


def md5_stream(handle) -> str:
    digest = hashlib.md5()
    for chunk in iter(lambda: handle.read(1024 * 1024), b""):
        digest.update(chunk)
    return digest.hexdigest()


def stable_id(prefix: str, value: str) -> str:
    return f"{prefix}:{hashlib.sha1(value.encode()).hexdigest()[:16]}"


def peak_candidates(
    path: Path,
    accession: str,
    fasta: Fasta,
) -> dict[str, list[tuple]]:
    candidates = defaultdict(set)
    with gzip.open(path, "rt") as peaks:
        for line_number, line in enumerate(peaks, 1):
            fields = line.rstrip().split("\t")
            chrom = fields[0]
            peak_start, peak_end = int(fields[1]), int(fields[2])
            centers = {
                (peak_start + peak_end) // 2,
                (peak_start + peak_end + 1) // 2,
            }
            for center in centers:
                start, end = center - 100, center + 100
                sequence = str(fasta[chrom][start:end]).upper()
                if len(sequence) == 200:
                    candidates[sequence].add(
                        (
                            chrom,
                            start,
                            end,
                            "+",
                            accession,
                            line_number,
                            peak_start,
                            peak_end,
                        )
                    )
    return {
        sequence: sorted(
            rows,
            key=lambda row: (
                chromosome_key(row[0]),
                row[1],
                row[2],
                row[4],
                row[5],
            ),
        )
        for sequence, rows in candidates.items()
    }


def merged_peak_intervals(path: Path) -> dict[str, list[tuple[int, int]]]:
    intervals = defaultdict(list)
    with gzip.open(path, "rt") as peaks:
        for line in peaks:
            fields = line.split("\t")
            intervals[fields[0]].append((int(fields[1]), int(fields[2])))
    merged = {}
    for chrom, values in intervals.items():
        values.sort()
        chrom_merged = []
        for start, end in values:
            if chrom_merged and start <= chrom_merged[-1][1]:
                chrom_merged[-1] = (
                    chrom_merged[-1][0],
                    max(chrom_merged[-1][1], end),
                )
            else:
                chrom_merged.append((start, end))
        merged[chrom] = chrom_merged
    return merged


def overlaps_peak(
    intervals: dict[str, list[tuple[int, int]]],
    chrom: str,
    start: int,
    end: int,
) -> bool:
    chrom_intervals = intervals.get(chrom, [])
    index = bisect_left(chrom_intervals, (end,))
    return index > 0 and chrom_intervals[index - 1][1] > start


def main() -> None:
    task_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=task_root / "input_data")
    parser.add_argument("--output-dir", type=Path, default=task_root / "processed_data")
    parser.add_argument(
        "--upstream-zip",
        type=Path,
        default=task_root / "raw_data" / "gradient_correction.zip",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=task_root.parent / "manifest.json",
    )
    parser.add_argument(
        "--encode-dir",
        type=Path,
        default=task_root / "raw_data" / "encode",
    )
    parser.add_argument(
        "--hg19",
        type=Path,
        default=task_root.parent / "reference_data" / "hg19.fa",
    )
    parser.add_argument(
        "--hg38",
        type=Path,
        default=task_root.parent / "reference_data" / "hg38.fa",
    )
    parser.add_argument(
        "--chain",
        type=Path,
        default=task_root.parent
        / "reference_data"
        / "hg19ToHg38.over.chain",
    )
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    parser.add_argument(
        "--evaluation-parquet",
        type=Path,
        default=task_root / "data-evaluation.parquet",
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest(args.manifest)
    task_contract = manifest["contracts"]["tasks"]["chip-seq"]
    peak_sources = chip_peak_sources(manifest)
    hg19 = Fasta(str(args.hg19), as_raw=True, sequence_always_upper=True)
    hg38 = Fasta(str(args.hg38), as_raw=True, sequence_always_upper=True)
    negative_record = peak_sources["negative_file"]
    negative_candidates = peak_candidates(
        args.encode_dir / f"{negative_record['accession']}.bed.gz",
        negative_record["accession"],
        hg19,
    )

    frames = []
    candidate_records = []
    seen_candidate_keys = set()
    positive_total = negative_total = 0
    with zipfile.ZipFile(args.upstream_zip) as upstream:
        for source in sorted(args.input_dir.glob("*_200.h5")):
            member = f"gradient_correction/data/{source.name}"
            with source.open("rb") as local, upstream.open(member) as archived:
                if md5_stream(local) != md5_stream(archived):
                    raise AssertionError(f"{source.name} differs from upstream archive")
            copied = args.output_dir / source.name
            copy_exact(source, copied)
            assert_h5_equal(source, copied)

            factor = source.stem.removesuffix("_200")
            positive_record = peak_sources["positive_files"][factor]
            positive_candidates = peak_candidates(
                args.encode_dir / f"{positive_record['accession']}.bed.gz",
                positive_record["accession"],
                hg19,
            )
            with h5py.File(source) as handle:
                for source_split, split in SPLITS.items():
                    onehot = handle[f"x_{source_split}"][:].transpose(0, 2, 1)
                    labels = handle[f"y_{source_split}"][:, 0]
                    if not np.all((onehot == 0) | (onehot == 1)):
                        raise AssertionError(f"non-binary one-hot values in {source.name}")
                    if not np.all(onehot.sum(axis=-1) == 1):
                        raise AssertionError(f"invalid one-hot values in {source.name}")
                    if not np.all((labels == 0) | (labels == 1)):
                        raise AssertionError(f"non-binary labels in {source.name}")
                    sequences = onehot_to_sequences(onehot)

                    records = []
                    for source_index, (sequence, label) in enumerate(
                        zip(sequences, labels)
                    ):
                        candidates = (
                            positive_candidates
                            if int(label) == 1
                            else negative_candidates
                        ).get(sequence, [])
                        if not candidates:
                            raise AssertionError(
                                f"{factor} {split} row {source_index} is absent "
                                "from its published source BED"
                            )
                        candidate_key = (factor, int(label), sequence)
                        if candidate_key not in seen_candidate_keys:
                            seen_candidate_keys.add(candidate_key)
                            for rank, candidate in enumerate(candidates):
                                candidate_records.append(
                                    {
                                        "factor": factor,
                                        "label": np.int8(label),
                                        "sequence": sequence,
                                        "candidate_rank": np.int32(rank),
                                        "chrom": candidate[0],
                                        "start": np.int64(candidate[1]),
                                        "end": np.int64(candidate[2]),
                                        "strand": candidate[3],
                                        "peak_accession": candidate[4],
                                        "peak_line": np.int64(candidate[5]),
                                        "peak_start": np.int64(candidate[6]),
                                        "peak_end": np.int64(candidate[7]),
                                    }
                                )
                        (
                            chrom,
                            start,
                            end,
                            strand,
                            accession,
                            line_number,
                            peak_start,
                            peak_end,
                        ) = candidates[0]
                        coordinate_count = len(
                            {
                                (candidate[0], candidate[1], candidate[2], candidate[3])
                                for candidate in candidates
                            }
                        )
                        if extract_sequence(hg19, chrom, start, end, strand) != sequence:
                            raise AssertionError("source BED coordinate mismatch")
                        example_id = f"{factor}:{split}:{source_index}"
                        canonical = min(sequence, reverse_complement(sequence))
                        records.append(
                            {
                                "split": split,
                                "sequence": sequence,
                                "label": np.int8(label),
                                "example_id": example_id,
                                "source_index": np.int64(source_index),
                                "factor": factor,
                                "cell_line": "GM12878",
                                "sequence_group_id": stable_id(
                                    f"{factor}:sequence", canonical
                                ),
                                "source_chrom": chrom,
                                "source_start": np.int64(start),
                                "source_end": np.int64(end),
                                "source_strand": strand,
                                "source_coordinate_count": np.int32(
                                    coordinate_count
                                ),
                                "source_bed_record_count": np.int32(
                                    len(candidates)
                                ),
                                "source_coordinates_unique": (
                                    coordinate_count == 1
                                ),
                                "source_peak_accession": accession,
                                "source_peak_line": np.int64(line_number),
                                "source_peak_start": np.int64(peak_start),
                                "source_peak_end": np.int64(peak_end),
                                "source_genome_build": "GRCh37/hg19",
                            }
                        )
                        if int(label) == 1:
                            positive_total += 1
                        else:
                            negative_total += 1
                    frames.append(pd.DataFrame(records))

    if positive_total != 187_308 or negative_total != 187_308:
        raise AssertionError(
            f"expected 187,308 positives and negatives, got "
            f"{positive_total:,} and {negative_total:,}"
        )
    candidate_path = (
        args.output_dir / "coordinate_recovery" / "source_candidates.parquet"
    )
    candidate_path.parent.mkdir(parents=True, exist_ok=True)
    candidate_tmp = candidate_path.with_suffix(".parquet.tmp")
    pd.DataFrame(candidate_records).to_parquet(
        candidate_tmp, index=False, compression="zstd"
    )
    candidate_tmp.replace(candidate_path)

    data = pd.concat(frames, ignore_index=True)
    source_loci = (
        data[
            [
                "source_chrom",
                "source_start",
                "source_end",
                "source_strand",
                "sequence",
            ]
        ]
        .drop_duplicates()
        .rename(
            columns={
                "source_chrom": "chrom",
                "source_start": "start",
                "source_end": "end",
                "source_strand": "strand",
            }
        )
        .reset_index(drop=True)
    )
    source_loci["source_id"] = [
        f"{row.chrom}:{row.start}-{row.end}:{row.strand}"
        for row in source_loci.itertuples(index=False)
    ]
    source_loci["coordinate_match_count"] = 1
    source_loci["coordinates_unique"] = True
    lifted = liftover_centers(
        source_loci,
        args.chain,
        args.output_dir / "coordinate_recovery" / "center_liftover",
    )
    lifted["coordinates_available"] = lifted["chrom"].notna()
    hg38_sequences = []
    sequence_matches = []
    edit_distances = []
    for row in lifted.itertuples(index=False):
        if pd.isna(row.chrom):
            hg38_sequences.append(None)
            sequence_matches.append(None)
            edit_distances.append(None)
            continue
        sequence = extract_sequence(
            hg38, row.chrom, int(row.start), int(row.end), row.strand
        )
        if len(sequence) != 200:
            raise AssertionError("strict center liftover did not yield 200 nt")
        hg38_sequences.append(sequence)
        sequence_matches.append(sequence == row.sequence)
        edit_distances.append(edit_distance(row.sequence, sequence))
    lifted["hg38_sequence"] = hg38_sequences
    lifted["hg38_sequence_matches_source"] = sequence_matches
    lifted["hg38_sequence_edit_distance"] = pd.array(
        edit_distances, dtype="Int64"
    )
    lifted["genome_build"] = np.where(
        lifted["coordinates_available"], "GRCh38/hg38", None
    )
    for column in ("start", "end", "liftover_start", "liftover_end"):
        lifted[column] = lifted[column].astype("Int64")
    lifted.to_parquet(
        args.output_dir / "coordinate_recovery" / "coordinates_hg38.parquet",
        index=False,
        compression="zstd",
    )

    data["source_id"] = [
        f"{row.source_chrom}:{row.source_start}-{row.source_end}:{row.source_strand}"
        for row in data.itertuples(index=False)
    ]
    coordinate_columns = [
        "source_id",
        "chrom",
        "start",
        "end",
        "strand",
        "liftover_start",
        "liftover_end",
        "liftover_match_count",
        "coordinates_unique",
        "selected_coordinates_unique",
        "coordinate_resolution",
        "coordinates_available",
        "hg38_sequence",
        "hg38_sequence_matches_source",
        "hg38_sequence_edit_distance",
        "genome_build",
    ]
    data = data.merge(
        lifted[coordinate_columns],
        on="source_id",
        validate="many_to_one",
        sort=False,
    )
    positive_intervals = {
        factor: merged_peak_intervals(
            args.encode_dir / f"{record['accession']}.bed.gz"
        )
        for factor, record in peak_sources["positive_files"].items()
    }
    data["negative_overlaps_positive_peak"] = [
        (
            row.label == 0
            and overlaps_peak(
                positive_intervals[row.factor],
                row.source_chrom,
                int(row.source_start),
                int(row.source_end),
            )
        )
        for row in data.itertuples(index=False)
    ]
    data["interval_component_id"] = interval_component_ids(
        data,
        "factor",
        "source_chrom",
        "source_start",
        "source_end",
    )
    data["archive_sequence_split_leakage"] = (
        data.groupby("sequence_group_id")["split"].transform("nunique").gt(1)
    )
    data["archive_interval_component_split_leakage"] = (
        data.groupby("interval_component_id")["split"]
        .transform("nunique")
        .gt(1)
    )
    ordered = ["split", "sequence", "label", "example_id"]
    data = data[ordered + [column for column in data if column not in ordered]]
    args.parquet.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.parquet.with_suffix(args.parquet.suffix + ".tmp")
    data.to_parquet(temporary, index=False, compression="zstd")
    temporary.replace(args.parquet)

    corrected = data[
        ~data["negative_overlaps_positive_peak"]
    ].reset_index(drop=True)
    corrected.insert(1, "archive_split", corrected["split"])
    evaluation_contract = task_contract["evaluation_view"]
    corrected["split"] = grouped_stratified_splits(
        corrected,
        "interval_component_id",
        ["factor", "label"],
        evaluation_contract["split_fractions"],
        evaluation_contract["seed"],
    )
    if (
        corrected.groupby("interval_component_id")["split"].nunique().max()
        != 1
    ):
        raise AssertionError("ChIP corrected split leaks interval components")
    corrected_tmp = args.evaluation_parquet.with_suffix(".parquet.tmp")
    corrected.to_parquet(corrected_tmp, index=False, compression="zstd")
    corrected_tmp.replace(args.evaluation_parquet)
    print(
        f"wrote {len(data):,} archive rows and {len(corrected):,} "
        "corrected evaluation rows"
    )


if __name__ == "__main__":
    main()
