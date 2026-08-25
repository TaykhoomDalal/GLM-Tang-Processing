#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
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
from scripts.common import (
    INTERMEDIATE_ALLOWLIST,
    OUTPUT_ALLOWLIST,
    chip_peak_sources,
    edit_distance,
    load_manifest,
    onehot_to_sequences,
    sha256,
)
from scripts.coordinate_mapping import extract_sequence, reverse_complement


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


def assert_file_equal(left: Path, right: Path, message: str) -> None:
    if left.stat().st_size != right.stat().st_size or sha256(left) != sha256(right):
        raise AssertionError(message)


def require_keys(value: dict, required: set[str], path: str) -> None:
    missing = required - set(value)
    if missing:
        raise AssertionError(f"{path}: missing keys {sorted(missing)}")


def string_list(value, path: str) -> list[str]:
    if not isinstance(value, list) or any(
        not isinstance(item, str) or not item for item in value
    ):
        raise AssertionError(f"{path}: expected a list of non-empty strings")
    if len(value) != len(set(value)):
        raise AssertionError(f"{path}: duplicate columns are not allowed")
    return value


def validate_manifest_contracts(manifest: dict) -> None:
    if not isinstance(manifest, dict):
        raise AssertionError("manifest.json: root must be an object")
    require_keys(
        manifest,
        {"sources", "outputs", "intermediates", "contracts"},
        "manifest.json",
    )
    if not isinstance(manifest["sources"], dict) or not manifest["sources"]:
        raise AssertionError("manifest.json.sources: expected a non-empty object")
    if not isinstance(manifest["outputs"], dict) or not manifest["outputs"]:
        raise AssertionError("manifest.json.outputs: expected a non-empty object")
    if (
        not isinstance(manifest["intermediates"], dict)
        or not manifest["intermediates"]
    ):
        raise AssertionError(
            "manifest.json.intermediates: expected a non-empty object"
        )
    expected_outputs = set(OUTPUT_ALLOWLIST)
    actual_outputs = set(manifest["outputs"])
    if actual_outputs != expected_outputs:
        raise AssertionError(
            "manifest.json.outputs: closed allowlist mismatch; "
            f"missing={sorted(expected_outputs - actual_outputs)}, "
            f"extra={sorted(actual_outputs - expected_outputs)}"
        )
    expected_intermediates = set(INTERMEDIATE_ALLOWLIST)
    actual_intermediates = set(manifest["intermediates"])
    if actual_intermediates != expected_intermediates:
        raise AssertionError(
            "manifest.json.intermediates: closed allowlist mismatch; "
            f"missing={sorted(expected_intermediates - actual_intermediates)}, "
            f"extra={sorted(actual_intermediates - expected_intermediates)}"
        )
    contract = manifest["contracts"]
    if not isinstance(contract, dict):
        raise AssertionError("manifest.json.contracts: expected an object")
    require_keys(
        contract,
        {"version", "shared", "tasks"},
        "manifest.json.contracts",
    )
    if contract["version"] != 2:
        raise AssertionError("manifest.json.contracts: expected schema version 2")
    outputs = manifest["outputs"]

    shared = contract["shared"]
    if not isinstance(shared, dict):
        raise AssertionError("manifest.json.contracts.shared: expected an object")
    require_keys(
        shared,
        {"split_values", "sequence_rule", "coordinate_rule", "identifier_rule"},
        "manifest.json.contracts.shared",
    )
    if shared["split_values"] != ["train", "val", "test"]:
        raise AssertionError("manifest.json.contracts.shared.split_values changed")
    for key in ("sequence_rule", "coordinate_rule", "identifier_rule"):
        if not isinstance(shared[key], str) or not shared[key]:
            raise AssertionError(f"manifest.json.contracts.shared.{key}: expected text")

    tasks = contract["tasks"]
    if not isinstance(tasks, dict) or not tasks:
        raise AssertionError("manifest.json.contracts.tasks: expected a non-empty object")
    peak_sources = chip_peak_sources(manifest)
    for task_name, task in tasks.items():
        task_path = f"manifest.json.contracts.tasks.{task_name}"
        if not isinstance(task, dict):
            raise AssertionError(f"{task_path}: expected an object")
        require_keys(
            task,
            {"input_columns", "target_column", "target_definition", "identifiers"},
            task_path,
        )
        if "group_columns" in task:
            raise AssertionError(
                f"{task_path}.group_columns is ambiguous; use identifiers fields"
            )
        input_columns = string_list(
            task["input_columns"], f"{task_path}.input_columns"
        )
        if not input_columns:
            raise AssertionError(f"{task_path}.input_columns: cannot be empty")
        if not isinstance(task["target_column"], str) or not task["target_column"]:
            raise AssertionError(f"{task_path}.target_column: expected text")
        if not isinstance(task["target_definition"], str) or not task["target_definition"]:
            raise AssertionError(f"{task_path}.target_definition: expected text")

        identifiers = task["identifiers"]
        if not isinstance(identifiers, dict):
            raise AssertionError(f"{task_path}.identifiers: expected an object")
        require_keys(
            identifiers,
            {
                "example_id_column",
                "stratification_columns",
                "leakage_group_columns",
                "bootstrap_unit_columns",
            },
            f"{task_path}.identifiers",
        )
        for key in (
            "stratification_columns",
            "leakage_group_columns",
            "bootstrap_unit_columns",
        ):
            string_list(identifiers[key], f"{task_path}.identifiers.{key}")
        if not identifiers["bootstrap_unit_columns"]:
            raise AssertionError(
                f"{task_path}.identifiers.bootstrap_unit_columns: cannot be empty"
            )
        if (
            not isinstance(identifiers["example_id_column"], str)
            or not identifiers["example_id_column"]
        ):
            raise AssertionError(
                f"{task_path}.identifiers.example_id_column: expected text"
            )
        strata = set(identifiers["stratification_columns"])
        grouped_units = set(identifiers["leakage_group_columns"]) | set(
            identifiers["bootstrap_unit_columns"]
        )
        if strata & grouped_units:
            raise AssertionError(
                f"{task_path}.identifiers: strata and grouped units overlap"
            )

        output = ROOT / task_name / "data.parquet"
        if not output.is_file():
            raise AssertionError(f"{task_path}: missing primary output {output}")
        primary_relative = output.relative_to(ROOT).as_posix()
        if primary_relative not in outputs:
            raise AssertionError(f"{task_path}: primary output is absent from manifest")
        columns = set(pq.read_schema(output).names)
        referenced = (
            input_columns
            + [task["target_column"], identifiers["example_id_column"]]
            + identifiers["stratification_columns"]
            + identifiers["leakage_group_columns"]
            + identifiers["bootstrap_unit_columns"]
        )
        for key in (
            "serialized_input_column",
            "target_mask_column",
            "target_mean_column",
            "raw_target_column",
            "derived_sequence_column",
        ):
            if key in task:
                if not isinstance(task[key], str) or not task[key]:
                    raise AssertionError(f"{task_path}.{key}: expected text")
                referenced.append(task[key])
        for key in ("exclude_from_features", "derived_sequence_columns"):
            if key in task:
                referenced.extend(string_list(task[key], f"{task_path}.{key}"))
        leakage_flag = identifiers.get("leakage_flag_column")
        if identifiers["leakage_group_columns"]:
            if not isinstance(leakage_flag, str) or not leakage_flag:
                raise AssertionError(
                    f"{task_path}.identifiers.leakage_flag_column: expected text"
                )
            referenced.append(leakage_flag)
        elif leakage_flag is not None:
            raise AssertionError(
                f"{task_path}.identifiers: leakage flag requires leakage groups"
            )
        missing_columns = set(referenced) - columns
        if missing_columns:
            raise AssertionError(
                f"{task_path}: columns absent from {output.name}: "
                f"{sorted(missing_columns)}"
            )

        if identifiers["leakage_group_columns"]:
            group_columns = identifiers["leakage_group_columns"]
            frame = pd.read_parquet(
                output,
                columns=["split", *group_columns, leakage_flag],
            )
            expected = (
                frame.groupby(group_columns, dropna=False)["split"]
                .transform("nunique")
                .gt(1)
            )
            assert_array_equal(
                frame[leakage_flag],
                expected,
                f"{task_name}: leakage flag differs from contract groups",
            )

        configs = task.get("configs")
        if configs is not None:
            if not isinstance(configs, dict) or not configs:
                raise AssertionError(f"{task_path}.configs: expected an object")
            default_config = task.get("default_config")
            if default_config not in configs:
                raise AssertionError(
                    f"{task_path}.default_config: must name a declared config"
                )
            config_paths = set()
            for config_name, config in configs.items():
                config_path = f"{task_path}.configs.{config_name}"
                if not isinstance(config, dict):
                    raise AssertionError(f"{config_path}: expected an object")
                require_keys(
                    config,
                    {"path", "window_length", "rows"},
                    config_path,
                )
                if (
                    not isinstance(config["path"], str)
                    or not config["path"]
                    or not isinstance(config["window_length"], int)
                    or config["window_length"] <= 0
                    or not isinstance(config["rows"], int)
                    or config["rows"] <= 0
                ):
                    raise AssertionError(f"{config_path}: invalid path/length/rows")
                if config["path"] in config_paths:
                    raise AssertionError(f"{config_path}: duplicate output path")
                config_paths.add(config["path"])
                config_output = ROOT / task_name / config["path"]
                if not config_output.resolve().is_relative_to(
                    (ROOT / task_name).resolve()
                ):
                    raise AssertionError(f"{config_path}: unsafe path")
                parquet = pq.ParquetFile(config_output)
                if parquet.metadata.num_rows != config["rows"]:
                    raise AssertionError(f"{config_path}: row count differs")
                relative_output = config_output.relative_to(ROOT).as_posix()
                if relative_output not in outputs:
                    raise AssertionError(
                        f"{config_path}: output is absent from manifest records"
                    )
                lengths = pq.read_table(
                    config_output,
                    columns=["window_length"],
                )["window_length"].unique().to_pylist()
                if lengths != [config["window_length"]]:
                    raise AssertionError(f"{config_path}: window length differs")
                source_config = config.get("source_config")
                if source_config is not None:
                    if source_config not in configs or source_config == config_name:
                        raise AssertionError(f"{config_path}: invalid source_config")
                    row_filter = config.get("row_filter")
                    if not isinstance(row_filter, dict):
                        raise AssertionError(f"{config_path}.row_filter: expected object")
                    require_keys(
                        row_filter,
                        {"column", "equals"},
                        f"{config_path}.row_filter",
                    )
                    if (
                        not isinstance(row_filter["column"], str)
                        or not row_filter["column"]
                    ):
                        raise AssertionError(
                            f"{config_path}.row_filter.column: expected text"
                        )

    chip_factors = set(
        pq.read_table(
            ROOT / "chip-seq/data.parquet",
            columns=["factor"],
        )["factor"]
        .unique()
        .to_pylist()
    )
    if set(peak_sources["positive_files"]) != chip_factors:
        raise AssertionError(
            "chip-seq peak source factors differ from the processed task"
        )

    cagi = tasks["cagi-variant-effect"]
    cagi_evaluator = cagi.get("evaluator")
    if not isinstance(cagi_evaluator, dict):
        raise AssertionError("cagi-variant-effect.evaluator: expected an object")
    require_keys(
        cagi_evaluator,
        {
            "split",
            "metric",
            "included_regulators",
            "cell_line_by_regulator",
            "summary_groups",
        },
        "cagi-variant-effect.evaluator",
    )
    regulators = string_list(
        cagi_evaluator["included_regulators"],
        "cagi-variant-effect.evaluator.included_regulators",
    )
    if (
        cagi_evaluator["split"] not in shared["split_values"]
        or not isinstance(cagi_evaluator["metric"], str)
        or not cagi_evaluator["metric"]
    ):
        raise AssertionError("CAGI evaluator split or metric is invalid")
    cell_lines = cagi_evaluator["cell_line_by_regulator"]
    summaries = cagi_evaluator["summary_groups"]
    if not isinstance(cell_lines, dict) or set(cell_lines) != set(regulators):
        raise AssertionError("CAGI evaluator cell-line mapping differs from strata")
    if any(not isinstance(value, str) or not value for value in cell_lines.values()):
        raise AssertionError("CAGI evaluator cell-line values must be text")
    if not isinstance(summaries, dict) or not summaries:
        raise AssertionError("CAGI evaluator summary_groups: expected an object")
    summarized = []
    for name, values in summaries.items():
        if not isinstance(name, str) or not name:
            raise AssertionError("CAGI evaluator summary group name is invalid")
        summarized.extend(
            string_list(values, f"CAGI evaluator summary_groups.{name}")
        )
    if sorted(summarized) != sorted(regulators):
        raise AssertionError("CAGI evaluator summary groups must partition regulators")
    default_cagi = cagi["configs"][cagi["default_config"]]
    if "source_config" not in default_cagi or "row_filter" not in default_cagi:
        raise AssertionError("CAGI default config must declare its source and filter")
    notebook_window = cagi.get("notebook_window_length")
    notebook_configs = [
        config
        for config in cagi["configs"].values()
        if "source_config" not in config
        and config["window_length"] == notebook_window
    ]
    if not isinstance(notebook_window, int) or len(notebook_configs) != 1:
        raise AssertionError("CAGI notebook window must name one base config")
    cagi_card = (ROOT / "cagi-variant-effect/HF_DATASET_CARD.md").read_text()
    for config_name in cagi["configs"]:
        if (
            f"config_name: {config_name}" not in cagi_card
            or f"path: {config_name}.parquet" not in cagi_card
        ):
            raise AssertionError(
                f"CAGI HF card config {config_name} differs from output manifest"
            )

    splicing = tasks["alternative-splicing"]
    tissues = string_list(
        splicing.get("tissue_order"),
        "alternative-splicing.tissue_order",
    )
    transform = splicing.get("target_transform")
    evaluator = splicing.get("evaluator")
    validation_filter = splicing.get("validation_filter")
    if not isinstance(transform, dict):
        raise AssertionError("alternative-splicing.target_transform: expected object")
    require_keys(
        transform,
        {"kind", "missing_value", "percentage_scale", "clip_epsilon"},
        "alternative-splicing.target_transform",
    )
    if (
        transform["kind"] != "psi_logit_deviation_from_mean"
        or not isinstance(transform["missing_value"], (int, float))
        or not isinstance(transform["percentage_scale"], (int, float))
        or transform["percentage_scale"] <= 0
        or not isinstance(transform["clip_epsilon"], (int, float))
        or not 0 < transform["clip_epsilon"] < 0.5
    ):
        raise AssertionError("alternative-splicing.target_transform is invalid")
    if not isinstance(validation_filter, dict):
        raise AssertionError("alternative-splicing.validation_filter: expected object")
    threshold = validation_filter.get("minimum_psi_standard_deviation")
    if not isinstance(threshold, (int, float)) or threshold < 0:
        raise AssertionError("alternative-splicing validation threshold is invalid")
    if not isinstance(evaluator, dict):
        raise AssertionError("alternative-splicing.evaluator: expected object")
    require_keys(
        evaluator,
        {
            "split",
            "metric",
            "minimum_observed_tissues",
            "minimum_max_absolute_psi_deviation",
            "require_label_mask",
        },
        "alternative-splicing.evaluator",
    )
    if (
        evaluator["split"] not in shared["split_values"]
        or not isinstance(evaluator["metric"], str)
        or not evaluator["metric"]
        or not isinstance(evaluator["minimum_observed_tissues"], int)
        or evaluator["minimum_observed_tissues"] <= 0
        or not isinstance(
            evaluator["minimum_max_absolute_psi_deviation"],
            (int, float),
        )
        or evaluator["minimum_max_absolute_psi_deviation"] < 0
        or evaluator["require_label_mask"] is not True
    ):
        raise AssertionError("alternative-splicing.evaluator is invalid")
    splicing_schema = pq.read_schema(ROOT / "alternative-splicing/data.parquet")
    for column in (splicing["target_column"], splicing["target_mask_column"]):
        field_type = splicing_schema.field(column).type
        if getattr(field_type, "list_size", None) != len(tissues):
            raise AssertionError(
                f"alternative-splicing.{column}: vector length differs from tissue order"
            )
    for key in ("target_mask_rule", "evaluation_mask_rule"):
        if not isinstance(splicing.get(key), str) or not splicing[key]:
            raise AssertionError(f"alternative-splicing.{key}: expected text")
    for document in (
        ROOT / "alternative-splicing/README.md",
        ROOT / "alternative-splicing/HF_DATASET_CARD.md",
    ):
        text = document.read_text()
        position = -1
        for index, tissue in enumerate(tissues):
            marker = f"{index:2d}  {tissue}"
            position = text.find(marker, position + 1)
            if position < 0:
                raise AssertionError(
                    f"{document}: tissue order differs from task contract"
                )
    print("manifest contracts: schema and identifier semantics match")


def verify_manifest(manifest: dict) -> None:
    for kind in ("outputs", "intermediates"):
        for relative, expected in manifest[kind].items():
            path = ROOT / relative
            if not path.is_file() or path.is_symlink():
                raise FileNotFoundError(f"missing regular {kind[:-1]} file: {path}")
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
    print("manifest outputs and intermediates: all hashes and schemas match")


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


def verify_chip(manifest: dict) -> None:
    peak_sources = chip_peak_sources(manifest)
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
            peak_sources["positive_files"][row.factor]
            if row.label == 1
            else peak_sources["negative_file"]
        )
        if row.source_peak_accession != expected["accession"]:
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
    verification_root = ROOT / ".verification"
    temporary = verification_root / f"chip-liftover-{os.getpid()}"
    shutil.rmtree(temporary, ignore_errors=True)
    temporary.mkdir(parents=True)
    try:
        source_bed = temporary / "source-centers.bed"
        lifted_bed = temporary / "lifted.bed"
        unmapped_bed = temporary / "unmapped.bed"
        retained_liftover = (
            ROOT / "chip-seq/processed_data/coordinate_recovery/center_liftover"
        )
        with source_bed.open("w") as output:
            for index, row in enumerate(source_loci.itertuples(index=False)):
                center_start = row.source_start + 99
                output.write(
                    f"{row.source_chrom}\t{center_start}\t{center_start + 2}\t"
                    f"{index}\t0\t{row.source_strand}\n"
                )
        assert_file_equal(
            source_bed,
            retained_liftover / "source-hg19.bed",
            "ChIP retained liftover source BED differs",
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
        for generated, retained in (
            (lifted_bed, "lifted-hg38.bed"),
            (unmapped_bed, "unmapped-hg38.bed"),
        ):
            assert_file_equal(
                generated,
                retained_liftover / retained,
                f"ChIP retained {retained} differs",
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
    finally:
        shutil.rmtree(temporary)
        try:
            verification_root.rmdir()
        except OSError:
            pass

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


def cagi_expected_order(hg19: Fasta, window_length: int) -> list[str]:
    expected = []
    half_window = window_length // 2
    variant_index = half_window - 1
    root = ROOT / "cagi-variant-effect/input_data/raw"
    for filename in CAGI_SOURCE_FILES:
        source_set, regulator = filename.removesuffix(".tsv").split("_", 1)
        frame = pd.read_csv(root / filename, skiprows=7, sep="\t", header=None)
        for row in frame.itertuples(index=False):
            chrom = f"chr{row[0]}"
            pos = int(row[1])
            ref, alt = row[2], row[3]
            sequence = str(
                hg19[chrom][pos - half_window : pos + half_window]
            ).upper()
            if len(sequence) == window_length and sequence[variant_index] == ref:
                expected.append(
                    f"{chrom}:{pos}:{ref}:{alt}:{regulator}:{source_set}"
                )
    return expected


def verify_cagi(contract: dict) -> None:
    configs = contract["configs"]
    evaluator = contract["evaluator"]
    base_configs = {
        name: config
        for name, config in configs.items()
        if "source_config" not in config
    }
    retained_row_counts = {config["rows"] for config in base_configs.values()}
    if len(retained_row_counts) != 1:
        raise AssertionError("CAGI base config row counts differ")
    retained_rows = retained_row_counts.pop()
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
    expected_order = cagi_expected_order(
        hg19,
        contract["notebook_window_length"],
    )
    if len(expected_order) != retained_rows:
        raise AssertionError("CAGI independent retained-row count differs")
    all_data = {}
    for config_name, config in base_configs.items():
        path = ROOT / "cagi-variant-effect" / config["path"]
        data = pd.read_parquet(path)
        length = config["window_length"]
        if len(data) != config["rows"] or not data["source_index"].equals(
            pd.Series(np.arange(len(data)), dtype=np.int64)
        ):
            raise AssertionError(f"{path.name}: row identity/order differs")
        assert_array_equal(
            data["example_id"], expected_order, f"{path.name}: archive order differs"
        )
        expected_membership = data["regulator"].isin(
            evaluator["included_regulators"]
        )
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
        all_data[config_name] = data

    default_name = contract["default_config"]
    default_config = configs[default_name]
    default = pd.read_parquet(
        ROOT / "cagi-variant-effect" / default_config["path"]
    )
    official = all_data[default_config["source_config"]]
    row_filter = default_config["row_filter"]
    official = official[
        official[row_filter["column"]].eq(row_filter["equals"])
    ].reset_index(drop=True)
    pd.testing.assert_frame_equal(default, official, check_exact=True)
    notebook_window = contract["notebook_window_length"]
    h5_path = (
        ROOT
        / f"cagi-variant-effect/processed_data/{notebook_window}/CAGI_onehot.h5"
    )
    notebook_configs = [
        name
        for name, config in base_configs.items()
        if config["window_length"] == notebook_window
    ]
    if len(notebook_configs) != 1:
        raise AssertionError("CAGI notebook window must map to one base config")
    full_notebook = all_data[notebook_configs[0]]
    verification_root = ROOT / ".verification"
    temporary = verification_root / f"cagi-liftover-{os.getpid()}"
    shutil.rmtree(temporary, ignore_errors=True)
    temporary.mkdir(parents=True)
    try:
        source_bed = temporary / "source-hg19.bed"
        lifted_bed = temporary / "lifted-hg38.bed"
        unmapped_bed = temporary / "unmapped-hg38.bed"
        retained_liftover = ROOT / "cagi-variant-effect/processed_data/liftover"
        with source_bed.open("w") as output:
            for index, row in enumerate(full_notebook.itertuples(index=False)):
                output.write(
                    f"{row.source_chrom}\t{row.source_pos - 1}\t{row.source_pos}\t"
                    f"{index}\t0\t+\n"
                )
        assert_file_equal(
            source_bed,
            retained_liftover / "source-hg19.bed",
            "CAGI retained liftover source BED differs",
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
        for generated, retained in (
            (lifted_bed, "lifted-hg38.bed"),
            (unmapped_bed, "unmapped-hg38.bed"),
        ):
            assert_file_equal(
                generated,
                retained_liftover / retained,
                f"CAGI retained {retained} differs",
            )
    finally:
        shutil.rmtree(temporary)
        try:
            verification_root.rmdir()
        except OSError:
            pass

    with h5py.File(h5_path) as source:
        for start in range(0, len(full_notebook), 128):
            end = min(start + 128, len(full_notebook))
            rows = full_notebook.iloc[start:end]
            assert_array_equal(
                onehot_to_sequences(source["ref"][start:end]),
                rows["sequence"],
                "CAGI notebook reference one-hot differs",
            )
            assert_array_equal(
                onehot_to_sequences(source["alt"][start:end]),
                rows["alt_sequence"],
                "CAGI notebook alternate one-hot differs",
            )
    print("CAGI: all model windows, targets, alleles, and hg38 metadata match")


def logit(values: np.ndarray, epsilon: float) -> np.ndarray:
    values = np.clip(values, epsilon, 1 - epsilon)
    return np.log(values) - np.log(1 - values)


def verify_splicing(contract: dict) -> None:
    tissues = contract["tissue_order"]
    transform = contract["target_transform"]
    evaluator = contract["evaluator"]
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
            psi[psi == transform["missing_value"]] = np.nan
            mean = np.nanmean(psi, axis=1)[:, None]
            if np.mean(mean) > 1:
                psi /= transform["percentage_scale"]
                mean /= transform["percentage_scale"]
            target = logit(psi, transform["clip_epsilon"])
            mean_logit = logit(mean, transform["clip_epsilon"])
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
            observed = np.sum(np.isfinite(delta), axis=1)
            maximum_delta_psi = np.nanmax(
                np.abs(1 / (1 + np.exp(-target)) - 1 / (1 + np.exp(-mean_logit))),
                axis=1,
            )
            expected_evaluation = (
                observed >= evaluator["minimum_observed_tissues"]
            ) & (
                maximum_delta_psi
                >= evaluator["minimum_max_absolute_psi_deviation"]
            )
            assert_array_equal(
                rows["evaluation_included"],
                expected_evaluation,
                "splice evaluation filter differs",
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
    query_path = (
        ROOT / "eclip-seq/processed_data/coordinate_recovery/queries-hg38.fa"
    )
    with query_path.open() as queries:
        for query, sequence in enumerate(sequences):
            if queries.readline() != f">{query}\n":
                raise AssertionError("eCLIP retained query FASTA order differs")
            if queries.readline() != f"{sequence}\n":
                raise AssertionError("eCLIP retained query FASTA sequence differs")
        if queries.read(1):
            raise AssertionError("eCLIP retained query FASTA has trailing content")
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=ROOT / "manifest.json")
    args = parser.parse_args()
    manifest = load_manifest(args.manifest)
    validate_manifest_contracts(manifest)
    verify_manifest(manifest)
    contracts = manifest["contracts"]["tasks"]
    verify_lenti()
    verify_chip(manifest)
    verify_cagi(contracts["cagi-variant-effect"])
    verify_splicing(contracts["alternative-splicing"])
    verify_insert()
    verify_eclip()


if __name__ == "__main__":
    main()
