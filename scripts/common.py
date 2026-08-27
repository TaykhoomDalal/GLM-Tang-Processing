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
    "chip-seq/data-evaluation.parquet",
    "cagi-variant-effect/data-230-all.parquet",
    "cagi-variant-effect/data-4096-all.parquet",
    "cagi-variant-effect/data-512-all.parquet",
    "cagi-variant-effect/data-5994-all.parquet",
    "cagi-variant-effect/data-998-all.parquet",
    "cagi-variant-effect/data-assay.parquet",
    "cagi-variant-effect/data.parquet",
    "alternative-splicing/data.parquet",
    "insert-seq/data.parquet",
    "insert-seq/data-evaluation.parquet",
    "eclip-seq/data.parquet",
    "eclip-seq/data-evaluation.parquet",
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


def interval_component_ids(
    data: pd.DataFrame,
    entity_column: str,
    chrom_column: str,
    start_column: str,
    end_column: str,
) -> pd.Series:
    component_ids = pd.Series(index=data.index, dtype="string")
    for entity, entity_rows in data.groupby(entity_column, sort=False):
        for chrom, chrom_rows in entity_rows.groupby(chrom_column, sort=False):
            intervals = (
                chrom_rows[[start_column, end_column]]
                .drop_duplicates()
                .sort_values([start_column, end_column])
            )
            components = []
            members = []
            component_start = component_end = None
            for row in intervals.itertuples(index=False):
                start, end = int(row[0]), int(row[1])
                if component_end is None or start >= component_end:
                    if members:
                        components.append(
                            (component_start, component_end, members)
                        )
                    component_start, component_end = start, end
                    members = [(start, end)]
                else:
                    component_end = max(component_end, end)
                    members.append((start, end))
            if members:
                components.append((component_start, component_end, members))
            lookup = {
                interval: f"{entity}:{chrom}:{start}-{end}"
                for start, end, component in components
                for interval in component
            }
            component_ids.loc[chrom_rows.index] = [
                lookup[(int(start), int(end))]
                for start, end in zip(
                    chrom_rows[start_column],
                    chrom_rows[end_column],
                )
            ]
    if component_ids.isna().any():
        raise AssertionError("interval component assignment is incomplete")
    return component_ids


def grouped_stratified_splits(
    data: pd.DataFrame,
    group_column: str,
    strata_columns: list[str],
    fractions: dict[str, float],
    seed: int,
) -> pd.Series:
    if (
        not fractions
        or any(value <= 0 for value in fractions.values())
        or not np.isclose(sum(fractions.values()), 1)
    ):
        raise ValueError("split fractions must be positive and sum to one")
    strata = (
        data[strata_columns]
        .astype("string")
        .fillna("<NA>")
        .agg("\x1f".join, axis=1)
    )
    counts = (
        pd.DataFrame({"group": data[group_column].astype(str), "stratum": strata})
        .value_counts(sort=False)
        .unstack(fill_value=0)
    )
    group_names = counts.index.to_numpy()
    count_matrix = counts.to_numpy(float)
    split_names = list(fractions)
    fraction_values = np.asarray([fractions[name] for name in split_names])
    stratum_totals = count_matrix.sum(axis=0)
    targets = np.asarray(
        [stratum_totals * fraction for fraction in fraction_values]
    )
    assigned = np.zeros_like(targets)
    group_sizes = count_matrix.sum(axis=1)
    rarity = np.min(
        np.where(count_matrix > 0, stratum_totals, np.inf),
        axis=1,
    )
    order = sorted(
        range(len(group_names)),
        key=lambda group_index: (
            rarity[group_index],
            -int(group_sizes[group_index]),
            hashlib.sha1(
                f"{seed}:{group_names[group_index]}".encode()
            ).hexdigest(),
        ),
    )
    assignments = np.full(len(group_names), -1, dtype=np.int8)
    denominators = targets + 1
    for group_index in order:
        group_counts = count_matrix[group_index]
        costs = []
        for split_index in range(len(split_names)):
            before = assigned[split_index] - targets[split_index]
            after = before + group_counts
            costs.append(
                float(
                    np.sum(
                        (after * after - before * before)
                        / denominators[split_index]
                    )
                )
            )
        selected = min(
            range(len(split_names)),
            key=lambda index: (costs[index], index),
        )
        assigned[selected] += group_counts
        assignments[group_index] = selected
    stratum_groups = [
        np.flatnonzero(count_matrix[:, index] > 0)
        for index in range(count_matrix.shape[1])
    ]
    for stratum_index in np.argsort(stratum_totals):
        groups = stratum_groups[stratum_index]
        if len(groups) < len(split_names):
            continue
        present = set(assignments[groups])
        for missing_index in [
            index
            for index in range(len(split_names))
            if index not in present
        ]:
            candidates = []
            for group_index in groups:
                current_index = int(assignments[group_index])
                if current_index == missing_index:
                    continue
                group_counts = count_matrix[group_index]
                safe = True
                for affected_index, value in enumerate(group_counts):
                    if not value:
                        continue
                    affected_groups = stratum_groups[affected_index]
                    if (
                        len(affected_groups) >= len(split_names)
                        and np.sum(
                            assignments[affected_groups] == current_index
                        )
                        <= 1
                    ):
                        safe = False
                        break
                if not safe:
                    continue
                before_current = assigned[current_index] - targets[current_index]
                before_missing = assigned[missing_index] - targets[missing_index]
                after_current = before_current - group_counts
                after_missing = before_missing + group_counts
                cost = float(
                    np.sum(
                        (
                            after_current * after_current
                            - before_current * before_current
                        )
                        / denominators[current_index]
                    )
                    + np.sum(
                        (
                            after_missing * after_missing
                            - before_missing * before_missing
                        )
                        / denominators[missing_index]
                    )
                )
                candidates.append(
                    (cost, str(group_names[group_index]), group_index)
                )
            if not candidates:
                raise AssertionError(
                    f"cannot represent feasible stratum {counts.columns[stratum_index]}"
                )
            _, _, selected_group = min(candidates)
            old_index = int(assignments[selected_group])
            selected_counts = count_matrix[selected_group]
            assigned[old_index] -= selected_counts
            assigned[missing_index] += selected_counts
            assignments[selected_group] = missing_index
            present.add(missing_index)
    assignment_map = {
        str(group): split_names[int(assignments[index])]
        for index, group in enumerate(group_names)
    }
    result = data[group_column].astype(str).map(assignment_map).astype("string")
    if result.isna().any():
        raise AssertionError("grouped split assignment is incomplete")
    return result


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
