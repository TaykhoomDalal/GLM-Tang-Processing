from __future__ import annotations

import hashlib
import json
import re
import shutil
from pathlib import Path, PurePosixPath

import h5py
import numpy as np
import pandas as pd


BASES = np.array([b"A", b"C", b"G", b"T"], dtype="S1")
OUTPUT_ALLOWLIST = (
    "lenti-mpra/data.parquet",
    "chip-seq/data.parquet",
    "cagi-variant-effect/data-230-all.parquet",
    "cagi-variant-effect/data-4096-all.parquet",
    "cagi-variant-effect/data-512-all.parquet",
    "cagi-variant-effect/data-5994-all.parquet",
    "cagi-variant-effect/data-998-all.parquet",
    "cagi-variant-effect/data-assay.parquet",
    "cagi-variant-effect/data.parquet",
    "alternative-splicing/data.parquet",
    "insert-seq/data.parquet",
    "eclip-seq/data.parquet",
    "lenti-mpra/processed_data/HepG2_data.h5",
    "lenti-mpra/processed_data/K562_data.h5",
    "chip-seq/processed_data/ATF2_200.h5",
    "chip-seq/processed_data/Arid3_200.h5",
    "chip-seq/processed_data/BACH1_200.h5",
    "chip-seq/processed_data/CTCF_200.h5",
    "chip-seq/processed_data/ELK1_200.h5",
    "chip-seq/processed_data/GABPA_200.h5",
    "chip-seq/processed_data/MAX_200.h5",
    "chip-seq/processed_data/REST_200.h5",
    "chip-seq/processed_data/SRF_200.h5",
    "chip-seq/processed_data/ZNF24_200.h5",
    "chip-seq/processed_data/coordinate_recovery/coordinates_hg38.parquet",
    "chip-seq/processed_data/coordinate_recovery/source_candidates.parquet",
    "cagi-variant-effect/processed_data/combined_cagi.bed_like.tsv",
    "cagi-variant-effect/processed_data/4096/cagi.bed",
    "cagi-variant-effect/processed_data/4096/cagi.fa",
    "cagi-variant-effect/processed_data/4096/final_cagi_metadata.csv",
    "cagi-variant-effect/processed_data/4096/CAGI_onehot.h5",
    "cagi-variant-effect/processed_data/liftover/coordinates_hg38.parquet",
    "alternative-splicing/processed_data/delta_logit.h5",
    "alternative-splicing/processed_data/seq.h5",
    "insert-seq/processed_data/insert_dataset.h5",
    "eclip-seq/processed_data/HNRNPK_K562_200.h5",
    "eclip-seq/processed_data/PTBP1_K562_200.h5",
    "eclip-seq/processed_data/PUM2_K562_200.h5",
    "eclip-seq/processed_data/QKI_K562_200.h5",
    "eclip-seq/processed_data/RBFOX2_K562_200.h5",
    "eclip-seq/processed_data/SF3B4_K562_200.h5",
    "eclip-seq/processed_data/SRSF1_K562_200.h5",
    "eclip-seq/processed_data/TARDBP_K562_200.h5",
    "eclip-seq/processed_data/TIA1_K562_200.h5",
    "eclip-seq/processed_data/U2AF1_K562_200.h5",
    "eclip-seq/processed_data/coordinate_recovery/coordinates_hg38.parquet",
)

INTERMEDIATE_ALLOWLIST = (
    "chip-seq/processed_data/coordinate_recovery/center_liftover/lifted-hg38.bed",
    "chip-seq/processed_data/coordinate_recovery/center_liftover/source-hg19.bed",
    "chip-seq/processed_data/coordinate_recovery/center_liftover/unmapped-hg38.bed",
    "cagi-variant-effect/processed_data/liftover/lifted-hg38.bed",
    "cagi-variant-effect/processed_data/liftover/source-hg19.bed",
    "cagi-variant-effect/processed_data/liftover/unmapped-hg38.bed",
    "eclip-seq/processed_data/coordinate_recovery/alignments-hg38.paf",
    "eclip-seq/processed_data/coordinate_recovery/queries-hg38.fa",
)


def load_manifest(path: Path | None = None) -> dict:
    manifest_path = path or Path(__file__).resolve().parents[1] / "manifest.json"
    return json.loads(manifest_path.read_text())


def chip_peak_sources(manifest: dict) -> dict:
    try:
        sources = manifest["sources"]
        contract = manifest["contracts"]["tasks"]["chip-seq"]["peak_sources"]
    except (KeyError, TypeError) as error:
        raise ValueError(
            "manifest is missing the ChIP-seq peak source contract"
        ) from error
    if not isinstance(sources, dict) or not isinstance(contract, dict):
        raise ValueError("ChIP-seq peak source contract must be an object")
    if set(contract) != {"assembly", "positive_files", "negative_file"}:
        raise ValueError("ChIP-seq peak source contract has unexpected keys")
    if contract["assembly"] != "hg19":
        raise ValueError("ChIP-seq peak source assembly must be hg19")
    positives = contract["positive_files"]
    if not isinstance(positives, dict) or not positives:
        raise ValueError("ChIP-seq positive peak sources must be a non-empty object")

    records = [*positives.items(), ("negative", contract["negative_file"])]
    seen_accessions = set()
    seen_paths = set()
    for label, record in records:
        if not isinstance(label, str) or not label:
            raise ValueError("ChIP-seq peak source labels must be non-empty strings")
        if not isinstance(record, dict) or set(record) != {
            "experiment",
            "accession",
            "path",
        }:
            raise ValueError(f"invalid ChIP-seq peak source record: {label}")
        experiment = record["experiment"]
        accession = record["accession"]
        relative = record["path"]
        if not re.fullmatch(r"ENCSR[A-Z0-9]{6}", experiment):
            raise ValueError(f"invalid ENCODE experiment accession: {experiment}")
        if not re.fullmatch(r"ENCFF[A-Z0-9]{6}", accession):
            raise ValueError(f"invalid ENCODE file accession: {accession}")
        expected_path = f"chip-seq/raw_data/encode/{accession}.bed.gz"
        if (
            not isinstance(relative, str)
            or PurePosixPath(relative).is_absolute()
            or ".." in PurePosixPath(relative).parts
            or relative != expected_path
        ):
            raise ValueError(f"invalid ChIP-seq source path: {relative}")
        if accession in seen_accessions or relative in seen_paths:
            raise ValueError(f"duplicate ChIP-seq peak source: {accession}")
        seen_accessions.add(accession)
        seen_paths.add(relative)
        source = sources.get(relative)
        if (
            not isinstance(source, dict)
            or source.get("algorithm") != "md5"
            or not re.fullmatch(r"[0-9a-f]{32}", source.get("digest", ""))
        ):
            raise ValueError(
                f"manifest.sources lacks the pinned MD5 for {relative}"
            )
    return contract


def edit_distance(left: str, right: str) -> int:
    if left == right:
        return 0
    if len(left) > len(right):
        left, right = right, left
    previous = list(range(len(left) + 1))
    for row, right_base in enumerate(right, 1):
        current = [row]
        for column, left_base in enumerate(left, 1):
            current.append(
                min(
                    current[-1] + 1,
                    previous[column] + 1,
                    previous[column - 1] + (left_base != right_base),
                )
            )
        previous = current
    return previous[-1]


def onehot_to_sequences(onehot: np.ndarray) -> np.ndarray:
    if onehot.ndim != 3 or onehot.shape[-1] != 4:
        raise ValueError(f"expected (rows, length, 4), got {onehot.shape}")
    indices = onehot.argmax(axis=-1)
    chars = BASES[indices]
    chars[onehot.sum(axis=-1) == 0] = b"N"
    length = onehot.shape[1]
    return chars.copy().view(f"S{length}").reshape(-1).astype(str)


def copy_exact(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    shutil.copy2(source, temporary)
    temporary.replace(target)
    if sha256(source) != sha256(target):
        raise RuntimeError(f"copy mismatch: {source} != {target}")


def write_parquet(data: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    data.to_parquet(temporary, index=False, compression="zstd")
    temporary.replace(path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def assert_h5_equal(expected: Path, actual: Path, rows_per_chunk: int = 1024) -> None:
    with h5py.File(expected) as left, h5py.File(actual) as right:
        if set(left.keys()) != set(right.keys()):
            raise AssertionError(f"HDF5 keys differ: {expected} != {actual}")
        if dict(left.attrs) != dict(right.attrs):
            raise AssertionError(f"HDF5 attributes differ: {expected} != {actual}")
        for key in left:
            a, b = left[key], right[key]
            if not isinstance(a, h5py.Dataset) or not isinstance(b, h5py.Dataset):
                raise TypeError(f"nested HDF5 groups are unsupported: {key}")
            if a.shape != b.shape or a.dtype != b.dtype or dict(a.attrs) != dict(b.attrs):
                raise AssertionError(f"HDF5 dataset metadata differs: {key}")
            if not a.shape:
                if a[()] != b[()]:
                    raise AssertionError(f"HDF5 scalar differs: {key}")
                continue
            for start in range(0, a.shape[0], rows_per_chunk):
                stop = min(start + rows_per_chunk, a.shape[0])
                left_rows, right_rows = a[start:stop], b[start:stop]
                equal = (
                    np.array_equal(left_rows, right_rows, equal_nan=True)
                    if np.issubdtype(a.dtype, np.number)
                    else np.array_equal(left_rows, right_rows)
                )
                if not equal:
                    raise AssertionError(f"HDF5 values differ: {key}[{start}:{stop}]")
