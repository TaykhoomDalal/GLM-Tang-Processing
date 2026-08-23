#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from openpyxl import load_workbook
from pyfaidx import Fasta


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from common import edit_distance, onehot_to_sequences, sha256
from coordinate_mapping import extract_sequence, reverse_complement


PRIMARY_CHROMS = {f"chr{chrom}" for chrom in range(1, 23)} | {
    "chrX",
    "chrY",
    "chrM",
}
CAGI_SOURCE_FILES = (
    "challenge_IRF4.tsv",
    "challenge_TERT-HEK293T.tsv",
    "challenge_GP1BB.tsv",
    "challenge_HNF4A.tsv",
    "release_TERT-GBM.tsv",
    "challenge_HBG1.tsv",
    "challenge_IRF6.tsv",
    "release_PKLR.tsv",
    "challenge_LDLR.tsv",
    "release_ZFAND3.tsv",
    "challenge_MSMB.tsv",
    "challenge_SORT1.tsv",
    "release_F9.tsv",
    "release_MYCrs6983267.tsv",
    "challenge_ZFAND3.tsv",
    "release_HBB.tsv",
    "release_MSMB.tsv",
    "challenge_TERT-GBM.tsv",
    "release_SORT1.tsv",
    "release_TERT-HEK293T.tsv",
    "release_IRF4.tsv",
    "release_HNF4A.tsv",
    "challenge_F9.tsv",
    "challenge_HBB.tsv",
    "release_HBG1.tsv",
    "release_IRF6.tsv",
    "release_GP1BB.tsv",
    "challenge_PKLR.tsv",
    "release_LDLR.tsv",
    "challenge_MYCrs6983267.tsv",
)


def assert_array_equal(left, right, message: str) -> None:
    left = np.asarray(left)
    right = np.asarray(right)
    numeric = np.issubdtype(left.dtype, np.number) and np.issubdtype(
        right.dtype, np.number
    )
    equal = (
        np.array_equal(left, right, equal_nan=True)
        if numeric
        else np.array_equal(left, right)
    )
    if not equal:
        raise AssertionError(message)


def verify_manifest() -> None:
    manifest = json.loads((ROOT / "output_manifest.json").read_text())
    for relative, expected in manifest.items():
        path = ROOT / relative
        if not path.exists():
            raise FileNotFoundError(path)
        if path.stat().st_size != expected["bytes"]:
            raise AssertionError(f"{relative}: byte size changed")
        if sha256(path) != expected["sha256"]:
            raise AssertionError(f"{relative}: SHA-256 changed")
        if path.suffix == ".parquet":
            parquet = pq.ParquetFile(path)
            schema = [
                {
                    "name": field.name,
                    "type": str(field.type),
                    "nullable": field.nullable,
                }
                for field in parquet.schema_arrow
            ]
            if parquet.metadata.num_rows != expected["rows"]:
                raise AssertionError(f"{relative}: row count changed")
            if schema != expected["schema"]:
                raise AssertionError(f"{relative}: Arrow schema changed")
        elif path.suffix in {".h5", ".hdf5"}:
            with h5py.File(path) as handle:
                datasets = {
                    name: {
                        "shape": list(dataset.shape),
                        "dtype": str(dataset.dtype),
                    }
                    for name, dataset in handle.items()
                }
            if datasets != expected["datasets"]:
                raise AssertionError(f"{relative}: HDF5 schema changed")
    print("release manifest: all output hashes and schemas match")


def verify_lenti() -> None:
    columns = [
        "split",
        "sequence",
        "label",
        "example_id",
        "source_index",
        "source_fold",
        "cell_line",
        "aux_target_activity_average",
        "chrom",
        "start",
        "end",
        "strand",
        "sequence_matches_hg38",
        "sequence_edit_distance",
    ]
    parquet = pd.read_parquet(ROOT / "lenti-mpra/data.parquet", columns=columns)
    workbook = load_workbook(
        ROOT / "lenti-mpra/raw_data/Table S3 - large-scale lib design.xlsx",
        read_only=True,
        data_only=True,
    )
    hg38 = Fasta(
        str(ROOT / "reference_data/hg38.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    design_sheets = {
        "HepG2": ("HepG2 large-scale", 4),
        "K562": ("K562 large-scale", 2),
    }
    offset = 0
    for cell_line in ("HepG2", "K562"):
        sheet_name, header_row = design_sheets[cell_line]
        design_rows = workbook[sheet_name].iter_rows(
            min_row=header_row, values_only=True
        )
        headers = next(design_rows)
        sequence_column = headers.index(
            "230nt sequence (15nt 5' adaptor - 200nt element - 15nt 3' adaptor)"
        )
        design = {
            row[sequence_column]: dict(zip(headers, row))
            for row in design_rows
            if row[sequence_column]
        }
        with (
            h5py.File(
                ROOT / f"lenti-mpra/input_data/lentiMPRA_{cell_line}.h5"
            ) as source,
            h5py.File(
                ROOT / f"lenti-mpra/processed_data/{cell_line}_data.h5"
            ) as processed,
        ):
            for fold in range(1, 11):
                split = "train" if fold <= 8 else "val" if fold == 9 else "test"
                h5_split = "valid" if split == "val" else split
                onehot = source[f"{fold}_x"][:]
                sequences = onehot_to_sequences(onehot)
                labels = source[f"{fold}_y"][:]
                averages = source[f"{fold}_y_avg"][:]
                count = len(labels)
                rows = parquet.iloc[offset : offset + count]
                assert_array_equal(rows["split"], np.repeat(split, count), "lenti split")
                assert_array_equal(rows["sequence"], sequences, "lenti sequence order")
                assert_array_equal(rows["label"], labels, "lenti labels")
                assert_array_equal(
                    rows["source_index"], np.arange(count), "lenti source indexes"
                )
                assert_array_equal(
                    rows["source_fold"], np.repeat(fold, count), "lenti source folds"
                )
                assert_array_equal(
                    rows["aux_target_activity_average"], averages, "lenti y_avg"
                )
                assert_array_equal(
                    rows["example_id"],
                    [f"{cell_line}:{fold}:{index}" for index in range(count)],
                    "lenti example IDs",
                )
                processed_offset = sum(
                    len(source[f"{prior}_y"])
                    for prior in (
                        range(1, fold)
                        if fold <= 8
                        else ()
                    )
                )
                if fold <= 8:
                    h5_slice = slice(processed_offset, processed_offset + count)
                else:
                    h5_slice = slice(0, count)
                assert_array_equal(
                    processed[f"onehot_{h5_split}"][h5_slice],
                    onehot.astype(np.float32),
                    "lenti repacked one-hot",
                )
                assert_array_equal(
                    processed[f"y_{h5_split}"][h5_slice, 0],
                    labels,
                    "lenti repacked labels",
                )
                for row in rows.itertuples(index=False):
                    table_sequence = (
                        row.sequence
                        if row.sequence in design
                        else reverse_complement(row.sequence)
                    )
                    metadata = design[table_sequence]
                    expected_strand = metadata["str.hg38"]
                    if table_sequence != row.sequence:
                        expected_strand = "-" if expected_strand == "+" else "+"
                    if (
                        row.chrom != metadata["chr.hg38"]
                        or row.start != metadata["start.hg38"]
                        or row.end != metadata["stop.hg38"]
                        or row.strand != expected_strand
                    ):
                        raise AssertionError("lenti Table S3 coordinate mismatch")
                    genomic = extract_sequence(
                        hg38, row.chrom, row.start, row.end, row.strand
                    )
                    core = row.sequence[15:215]
                    if row.sequence_matches_hg38 != (core == genomic):
                        raise AssertionError("lenti hg38 match flag differs")
                    if row.sequence_edit_distance != edit_distance(core, genomic):
                        raise AssertionError("lenti hg38 edit distance differs")
                offset += count
    if offset != len(parquet):
        raise AssertionError("lenti parquet has unexpected trailing rows")
    print("lentiMPRA: ordered archive values and Table S3 metadata match")


def peak_lines(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt") as handle:
        return [line.rstrip().split("\t") for line in handle]


def chromosome_key(chrom: str) -> tuple[int, int | str]:
    if chrom.startswith("chr"):
        suffix = chrom[3:]
        if suffix.isdigit() and 1 <= int(suffix) <= 22:
            return 0, int(suffix)
        if suffix == "X":
            return 0, 23
        if suffix == "Y":
            return 0, 24
        if suffix == "M":
            return 0, 25
    return 1, chrom


def candidate_map(
    lines: list[list[str]], accession: str, fasta: Fasta
) -> dict[str, list[tuple]]:
    candidates = defaultdict(set)
    for line_number, fields in enumerate(lines, 1):
        chrom = fields[0]
        peak_start, peak_end = int(fields[1]), int(fields[2])
        for center in {
            (peak_start + peak_end) // 2,
            (peak_start + peak_end + 1) // 2,
        }:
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


def verify_chip() -> None:
    manifest = json.loads((ROOT / "chip-seq/source_files.json").read_text())
    data = pd.read_parquet(ROOT / "chip-seq/data.parquet")
    hg19 = Fasta(
        str(ROOT / "reference_data/hg19.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    hg38 = Fasta(
        str(ROOT / "reference_data/hg38.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    offset = 0
    for source_path in sorted((ROOT / "chip-seq/input_data").glob("*_200.h5")):
        factor = source_path.stem.removesuffix("_200")
        with h5py.File(source_path) as source:
            for source_split, split in (
                ("train", "train"),
                ("valid", "val"),
                ("test", "test"),
            ):
                sequences = onehot_to_sequences(
                    source[f"x_{source_split}"][:].transpose(0, 2, 1)
                )
                labels = source[f"y_{source_split}"][:, 0]
                count = len(labels)
                rows = data.iloc[offset : offset + count]
                assert_array_equal(rows["sequence"], sequences, "ChIP sequence order")
                assert_array_equal(rows["label"], labels, "ChIP labels")
                assert_array_equal(
                    rows["example_id"],
                    [f"{factor}:{split}:{index}" for index in range(count)],
                    "ChIP example IDs",
                )
                offset += count
    if offset != len(data):
        raise AssertionError("ChIP parquet has unexpected trailing rows")

    unique_sources = data[
        [
            "label",
            "factor",
            "sequence",
            "source_chrom",
            "source_start",
            "source_end",
            "source_strand",
            "source_candidate_count",
            "source_peak_accession",
            "source_peak_line",
            "source_peak_start",
            "source_peak_end",
        ]
    ].drop_duplicates()
    bed_cache = {
        accession: peak_lines(
            ROOT / f"chip-seq/raw_data/encode/{accession}.bed.gz"
        )
        for accession in data["source_peak_accession"].unique()
    }
    candidate_cache = {
        accession: candidate_map(lines, accession, hg19)
        for accession, lines in bed_cache.items()
    }
    sidecar = pd.read_parquet(
        ROOT
        / "chip-seq/processed_data/coordinate_recovery/source_candidates.parquet"
    )
    sidecar_lookup = {
        key: [
            (
                candidate.chrom,
                candidate.start,
                candidate.end,
                candidate.strand,
                candidate.peak_accession,
                candidate.peak_line,
                candidate.peak_start,
                candidate.peak_end,
            )
            for candidate in group.sort_values("candidate_rank").itertuples(
                index=False
            )
        ]
        for key, group in sidecar.groupby(
            ["factor", "label", "sequence"], sort=False
        )
    }
    for row in unique_sources.itertuples(index=False):
        expected = (
            manifest["positive_files"][row.factor]
            if row.label == 1
            else manifest["negative_file"]
        )
        if row.source_peak_accession != expected["file"]:
            raise AssertionError("ChIP peak accession differs")
        lines = bed_cache[row.source_peak_accession]
        if row.source_peak_line < 1 or row.source_peak_line > len(lines):
            raise AssertionError("ChIP peak line is out of range")
        fields = lines[row.source_peak_line - 1]
        peak_start, peak_end = int(fields[1]), int(fields[2])
        if (
            row.source_chrom != fields[0]
            or row.source_peak_start != peak_start
            or row.source_peak_end != peak_end
        ):
            raise AssertionError("ChIP peak provenance differs")
        allowed_centers = {
            (peak_start + peak_end) // 2,
            (peak_start + peak_end + 1) // 2,
        }
        if (row.source_start + 100) not in allowed_centers:
            raise AssertionError("ChIP source window is not peak centered")
        if (
            extract_sequence(
                hg19,
                row.source_chrom,
                row.source_start,
                row.source_end,
                row.source_strand,
            )
            != row.sequence
        ):
            raise AssertionError("ChIP source coordinate sequence differs")
        candidates = candidate_cache[row.source_peak_accession][row.sequence]
        if len(candidates) != row.source_candidate_count:
            raise AssertionError("ChIP source candidate count differs")
        expected_candidates = [
            candidate[:4] + candidate[4:]
            for candidate in candidates
        ]
        actual_candidates = sidecar_lookup[
            (row.factor, row.label, row.sequence)
        ]
        if actual_candidates != expected_candidates:
            raise AssertionError("ChIP source candidate sidecar differs")

    source_loci = data[
        [
            "source_id",
            "source_chrom",
            "source_start",
            "source_end",
            "source_strand",
            "chrom",
            "start",
            "end",
            "strand",
            "liftover_start",
            "liftover_end",
            "liftover_match_count",
            "coordinates_available",
        ]
    ].drop_duplicates("source_id")
    with tempfile.TemporaryDirectory() as temporary:
        temporary = Path(temporary)
        source_bed = temporary / "source-centers.bed"
        lifted_bed = temporary / "lifted.bed"
        unmapped_bed = temporary / "unmapped.bed"
        with source_bed.open("w") as output:
            for index, row in enumerate(source_loci.itertuples(index=False)):
                center_start = row.source_start + 99
                output.write(
                    f"{row.source_chrom}\t{center_start}\t{center_start + 2}\t"
                    f"{index}\t0\t{row.source_strand}\n"
                )
        subprocess.run(
            [
                "liftOver",
                "-multiple",
                "-minMatch=0.95",
                str(source_bed),
                str(ROOT / "reference_data/hg19ToHg38.over.chain"),
                str(lifted_bed),
                str(unmapped_bed),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        lifted = defaultdict(set)
        with lifted_bed.open() as mappings:
            for line in mappings:
                chrom, start, end, name, _, strand = line.rstrip().split("\t")[:6]
                lifted[int(name)].add(
                    (chrom, int(start), int(end), strand)
                )
        for index, row in enumerate(source_loci.itertuples(index=False)):
            candidates = sorted(
                lifted[index],
                key=lambda item: (
                    abs((item[2] - item[1]) - 2),
                    chromosome_key(item[0]),
                    item[1],
                    item[2],
                    item[3],
                ),
            )
            primary = [item for item in candidates if item[0] in PRIMARY_CHROMS]
            selected = (primary or candidates)
            if not selected:
                if row.coordinates_available:
                    raise AssertionError("ChIP strict liftover availability differs")
                continue
            chrom, lift_start, lift_end, strand = selected[0]
            center = (lift_start + lift_end) // 2
            if (
                not row.coordinates_available
                or row.chrom != chrom
                or row.start != center - 100
                or row.end != center + 100
                or row.strand != strand
                or row.liftover_start != lift_start
                or row.liftover_end != lift_end
                or row.liftover_match_count != len(candidates)
            ):
                raise AssertionError("ChIP strict center liftover differs")

    for row in data.drop_duplicates(
        ["chrom", "start", "end", "strand", "sequence"]
    ).itertuples(index=False):
        if not row.coordinates_available:
            if (
                not pd.isna(row.chrom)
                or not pd.isna(row.start)
                or not pd.isna(row.hg38_sequence)
            ):
                raise AssertionError("unmapped ChIP row has hg38 values")
            continue
        sequence = extract_sequence(
            hg38, row.chrom, int(row.start), int(row.end), row.strand
        )
        if sequence != row.hg38_sequence:
            raise AssertionError("ChIP hg38 sequence differs")
        if row.hg38_sequence_matches_source != (sequence == row.sequence):
            raise AssertionError("ChIP hg38 match flag differs")
        if row.hg38_sequence_edit_distance != edit_distance(row.sequence, sequence):
            raise AssertionError("ChIP hg38 edit distance differs")
    print("ChIP-seq: order, archived values, published peaks, and hg38 sequences match")


def cagi_sources() -> dict[str, tuple[float, float]]:
    sources = {}
    for path in (ROOT / "cagi-variant-effect/input_data/raw").glob("*.tsv"):
        source_set, regulator = path.stem.split("_", 1)
        frame = pd.read_csv(path, skiprows=7, sep="\t", header=None)
        for row in frame.itertuples(index=False):
            key = f"chr{row[0]}:{row[1]}:{row[2]}:{row[3]}:{regulator}:{source_set}"
            sources[key] = (float(row[4]), float(row[5]))
    return sources


def cagi_expected_order(hg19: Fasta) -> list[str]:
    expected = []
    root = ROOT / "cagi-variant-effect/input_data/raw"
    for filename in CAGI_SOURCE_FILES:
        source_set, regulator = filename.removesuffix(".tsv").split("_", 1)
        frame = pd.read_csv(root / filename, skiprows=7, sep="\t", header=None)
        for row in frame.itertuples(index=False):
            chrom = f"chr{row[0]}"
            pos = int(row[1])
            ref, alt = row[2], row[3]
            sequence = str(hg19[chrom][pos - 2048 : pos + 2048]).upper()
            if len(sequence) == 4096 and sequence[2047] == ref:
                expected.append(
                    f"{chrom}:{pos}:{ref}:{alt}:{regulator}:{source_set}"
                )
    return expected


def verify_cagi() -> None:
    hg19 = Fasta(
        str(ROOT / "reference_data/hg19.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    hg38 = Fasta(
        str(ROOT / "reference_data/hg38.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    sources = cagi_sources()
    expected_order = cagi_expected_order(hg19)
    if len(expected_order) != 18_442:
        raise AssertionError("CAGI independent retained-row count differs")
    all_paths = [
        ROOT / f"cagi-variant-effect/data-{length}-all.parquet"
        for length in (230, 512, 998, 4096, 5994)
    ]
    for path in all_paths:
        data = pd.read_parquet(path)
        length = int(data["window_length"].iloc[0])
        if len(data) != 18_442 or not data["source_index"].equals(
            pd.Series(np.arange(len(data)), dtype=np.int64)
        ):
            raise AssertionError(f"{path.name}: row identity/order differs")
        assert_array_equal(
            data["example_id"], expected_order, f"{path.name}: archive order differs"
        )
        expected_membership = data["regulator"].isin({"LDLR", "SORT1", "F9", "PKLR"})
        assert_array_equal(
            data["evaluation_included"],
            expected_membership,
            f"{path.name}: official evaluation membership differs",
        )
        for row in data.itertuples(index=False):
            expected_label, expected_confidence = sources[row.example_id]
            if row.label != expected_label or row.confidence != expected_confidence:
                raise AssertionError(f"{path.name}: source target differs")
            source_sequence = extract_sequence(
                hg19,
                row.source_chrom,
                row.source_start,
                row.source_end,
                row.source_strand,
            )
            if source_sequence != row.sequence or len(row.sequence) != length:
                raise AssertionError(f"{path.name}: hg19 sequence differs")
            if (
                row.sequence[row.variant_index] != row.source_ref
                or row.alt_sequence
                != row.sequence[: row.variant_index]
                + row.source_alt
                + row.sequence[row.variant_index + 1 :]
            ):
                raise AssertionError(f"{path.name}: source allele differs")
            hg38_sequence = extract_sequence(
                hg38, row.chrom, row.start, row.end, row.strand
            )
            if hg38_sequence != row.hg38_sequence:
                raise AssertionError(f"{path.name}: hg38 sequence differs")
            if (
                row.hg38_sequence[row.variant_index] != row.ref
                or row.hg38_alt_sequence
                != row.hg38_sequence[: row.variant_index]
                + row.alt
                + row.hg38_sequence[row.variant_index + 1 :]
            ):
                raise AssertionError(f"{path.name}: hg38 allele differs")
    default = pd.read_parquet(ROOT / "cagi-variant-effect/data.parquet")
    official = pd.read_parquet(all_paths[0])
    official = official[
        official["regulator"].isin({"LDLR", "SORT1", "F9", "PKLR"})
    ].reset_index(drop=True)
    pd.testing.assert_frame_equal(default, official, check_exact=True)
    h5_path = ROOT / "cagi-variant-effect/processed_data/4096/CAGI_onehot.h5"
    full_4096 = pd.read_parquet(all_paths[3])
    with h5py.File(h5_path) as source:
        for start in range(0, len(full_4096), 128):
            end = min(start + 128, len(full_4096))
            rows = full_4096.iloc[start:end]
            assert_array_equal(
                onehot_to_sequences(source["ref"][start:end]),
                rows["sequence"],
                "CAGI 4096 reference one-hot differs",
            )
            assert_array_equal(
                onehot_to_sequences(source["alt"][start:end]),
                rows["alt_sequence"],
                "CAGI 4096 alternate one-hot differs",
            )
    print("CAGI: all model windows, targets, alleles, and hg38 metadata match")


def logit(values: np.ndarray) -> np.ndarray:
    values = np.clip(values, 1e-5, 1 - 1e-5)
    return np.log(values) - np.log(1 - values)


def verify_splicing() -> None:
    contract = json.loads((ROOT / "task_contracts.json").read_text())
    tissues = contract["tasks"]["alternative-splicing"]["tissue_order"]
    data = pd.read_parquet(ROOT / "alternative-splicing/data.parquet")
    hg38 = Fasta(
        str(ROOT / "reference_data/hg38.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    with (
        h5py.File(ROOT / "alternative-splicing/processed_data/seq.h5") as seq_h5,
        h5py.File(
            ROOT / "alternative-splicing/processed_data/delta_logit.h5"
        ) as delta_h5,
    ):
        offset = 0
        for source_split, split in (
            ("test", "test"),
            ("valid", "val"),
            ("train", "train"),
        ):
            source = pd.read_csv(
                ROOT
                / f"alternative-splicing/input_data/gtex_{source_split}_psi.csv",
                index_col=0,
            )
            count = len(source)
            rows = data.iloc[offset : offset + count]
            assert_array_equal(rows["split"], np.repeat(split, count), "splice split")
            assert_array_equal(
                rows["example_id"], source["exon_id"].astype(str), "splice IDs"
            )
            psi = source[tissues].to_numpy(float)
            psi[psi == -1] = np.nan
            mean = np.nanmean(psi, axis=1)[:, None]
            if np.mean(mean) > 1:
                psi /= 100
                mean /= 100
            target = logit(psi)
            mean_logit = logit(mean)
            delta = target - mean_logit
            assert_array_equal(
                np.stack(rows["label"]), delta, "splice targets differ"
            )
            assert_array_equal(
                np.stack(rows["label_mask"]),
                np.isfinite(delta),
                "splice target mask differs",
            )
            assert_array_equal(
                rows["target_mean_logit"], mean_logit[:, 0], "splice means differ"
            )
            for local_index, row in enumerate(rows.itertuples(index=False)):
                acceptor = extract_sequence(
                    hg38,
                    row.chrom,
                    row.acceptor_chrom_start,
                    row.acceptor_chrom_end,
                    row.strand,
                )
                donor = extract_sequence(
                    hg38,
                    row.chrom,
                    row.donor_chrom_start,
                    row.donor_chrom_end,
                    row.strand,
                )
                if (
                    row.acceptor_sequence != acceptor
                    or row.donor_sequence != donor
                    or row.sequence != acceptor + donor
                ):
                    raise AssertionError("splicing sequence segments differ")
            for start in range(0, count, 256):
                end = min(start + 256, count)
                assert_array_equal(
                    onehot_to_sequences(
                        seq_h5[f"x_{source_split}"][start:end]
                    ),
                    rows["sequence"].iloc[start:end],
                    "splicing one-hot differs",
                )
            assert_array_equal(
                seq_h5[f"y_{source_split}"][:], target, "splicing HDF5 target"
            )
            assert_array_equal(
                delta_h5[f"y_{source_split}"][:, :, 0],
                delta,
                "splicing HDF5 delta target",
            )
            offset += count
    if offset != len(data):
        raise AssertionError("splicing parquet has unexpected trailing rows")
    print("alternative splicing: ordered source rows, masks, targets, and sequences match")


def verify_insert() -> None:
    task = ROOT / "insert-seq"
    if sha256(task / "input_data/insert_dataset.h5") != sha256(
        task / "processed_data/insert_dataset.h5"
    ):
        raise AssertionError("INSERT HDF5 copy differs")
    data = pd.read_parquet(task / "data.parquet")
    offset = 0
    with h5py.File(task / "input_data/insert_dataset.h5") as source:
        for source_split, split in (
            ("train", "train"),
            ("valid", "val"),
            ("test", "test"),
        ):
            count = len(source[f"Y_{source_split}"])
            rows = data.iloc[offset : offset + count]
            targets = source[f"Y_{source_split}"][:]
            assert_array_equal(rows["split"], np.repeat(split, count), "INSERT split")
            assert_array_equal(
                rows["sequence"],
                onehot_to_sequences(source[f"X_{source_split}"][:]),
                "INSERT sequences",
            )
            assert_array_equal(rows["label"], np.log1p(targets[:, 0]), "INSERT label")
            assert_array_equal(rows["raw_total_rna"], targets[:, 0], "INSERT raw target")
            assert_array_equal(
                rows["aux_target_run_on_rna"], targets[:, 1], "INSERT run-on target"
            )
            assert_array_equal(
                rows["aux_target_sort_seq"], targets[:, 2], "INSERT sort target"
            )
            offset += count
    if offset != len(data):
        raise AssertionError("INSERT parquet has unexpected trailing rows")
    print("INSERT-seq: archive order, sequences, and transformed targets match")


def verify_eclip() -> None:
    data = pd.read_parquet(ROOT / "eclip-seq/data.parquet")
    hg38 = Fasta(
        str(ROOT / "reference_data/hg38.fa"),
        as_raw=True,
        sequence_always_upper=True,
    )
    offset = 0
    for source_path in sorted((ROOT / "eclip-seq/input_data").glob("*.h5")):
        rbp = source_path.stem.removesuffix("_K562_200")
        if sha256(source_path) != sha256(
            ROOT / "eclip-seq/processed_data" / source_path.name
        ):
            raise AssertionError(f"{source_path.name}: processed copy differs")
        with h5py.File(source_path) as source:
            for source_split, split in (
                ("train", "train"),
                ("valid", "val"),
                ("test", "test"),
            ):
                sequences = onehot_to_sequences(
                    source[f"X_{source_split}"][:, :4, :].transpose(0, 2, 1)
                )
                labels = source[f"Y_{source_split}"][:, 0]
                count = len(labels)
                rows = data.iloc[offset : offset + count]
                assert_array_equal(rows["sequence"], sequences, "eCLIP sequences")
                assert_array_equal(rows["label"], labels, "eCLIP labels")
                assert_array_equal(
                    rows["example_id"],
                    [f"{rbp}:{split}:{index}" for index in range(count)],
                    "eCLIP example IDs",
                )
                offset += count
    if offset != len(data):
        raise AssertionError("eCLIP parquet has unexpected trailing rows")
    sequences = data["sequence"].drop_duplicates().tolist()
    exact = defaultdict(set)
    paf_path = (
        ROOT
        / "eclip-seq/processed_data/coordinate_recovery/alignments-hg38.paf"
    )
    with paf_path.open() as alignments:
        for line in alignments:
            fields = line.rstrip().split("\t")
            query = int(fields[0])
            length = int(fields[1])
            if (
                int(fields[2]) == 0
                and int(fields[3]) == length
                and int(fields[9]) == length
                and int(fields[10]) == length
            ):
                exact[query].add(
                    (
                        fields[5],
                        int(fields[7]),
                        int(fields[8]),
                        fields[4],
                    )
                )
    coordinate_rows = data.drop_duplicates("sequence").set_index("sequence")
    for query, sequence in enumerate(sequences):
        candidates = sorted(
            exact[query],
            key=lambda item: (
                chromosome_key(item[0]),
                item[1],
                item[2],
                item[3],
            ),
        )
        primary = [item for item in candidates if item[0] in PRIMARY_CHROMS]
        selected = primary or candidates
        if not selected:
            raise AssertionError("eCLIP exact mapping disappeared")
        chrom, start, end, strand = selected[0]
        row = coordinate_rows.loc[sequence]
        expected_resolution = (
            ("unique" if len(selected) == 1 else "ambiguous_first")
            + ("_primary_hg38" if primary else "_nonprimary_hg38")
        )
        if (
            row.chrom != chrom
            or row.start != start
            or row.end != end
            or row.strand != strand
            or row.coordinate_match_count != len(candidates)
            or row.primary_match_count != len(primary)
            or row.nonprimary_match_count != len(candidates) - len(primary)
            or row.coordinates_unique != (len(candidates) == 1)
            or row.selected_coordinates_unique != (len(selected) == 1)
            or row.contig_class != ("primary" if primary else "nonprimary")
            or row.coordinate_resolution != expected_resolution
        ):
            raise AssertionError("eCLIP ambiguity metadata differs")
    for row in data.drop_duplicates(
        ["chrom", "start", "end", "strand", "sequence"]
    ).itertuples(index=False):
        if extract_sequence(hg38, row.chrom, row.start, row.end, row.strand) != row.sequence:
            raise AssertionError("eCLIP coordinate sequence differs")
    print("eCLIP: ordered archive values and selected hg38 coordinates match")


def main() -> None:
    verify_manifest()
    verify_lenti()
    verify_chip()
    verify_cagi()
    verify_splicing()
    verify_insert()
    verify_eclip()


if __name__ == "__main__":
    main()
