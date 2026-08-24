#!/usr/bin/env python3
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import h5py
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.common import OUTPUT_ALLOWLIST, load_manifest, sha256


MANAGED_OUTPUT_DIRECTORIES = {
    "lenti-mpra/processed_data": set(),
    "chip-seq/processed_data": set(),
    "chip-seq/processed_data/coordinate_recovery": set(),
    "cagi-variant-effect/processed_data": set(),
    "cagi-variant-effect/processed_data/4096": set(),
    "cagi-variant-effect/processed_data/liftover": {
        "lifted-hg38.bed",
        "source-hg19.bed",
        "unmapped-hg38.bed",
    },
    "alternative-splicing/processed_data": set(),
    "insert-seq/processed_data": set(),
    "eclip-seq/processed_data": set(),
    "eclip-seq/processed_data/coordinate_recovery": {
        "alignments-hg38.paf",
        "queries-hg38.fa",
    },
}


def validate_closed_outputs(manifest: dict) -> list[Path]:
    expected = set(OUTPUT_ALLOWLIST)
    recorded = set(manifest["outputs"])
    if recorded != expected:
        raise RuntimeError(
            "manifest output allowlist mismatch: "
            f"missing={sorted(expected - recorded)}, "
            f"extra={sorted(recorded - expected)}"
        )

    paths = [ROOT / relative for relative in OUTPUT_ALLOWLIST]
    for path in paths:
        if not path.is_file() or path.is_symlink():
            raise FileNotFoundError(f"missing regular output file: {path}")

    tasks = manifest["contracts"]["tasks"]
    for task in tasks:
        task_root = ROOT / task
        expected_names = {
            Path(relative).name
            for relative in OUTPUT_ALLOWLIST
            if Path(relative).parent == Path(task)
        }
        actual_names = {
            path.name
            for path in task_root.iterdir()
            if (path.is_file() or path.is_symlink())
            and path.name.startswith("data")
            and path.suffix == ".parquet"
        }
        if actual_names != expected_names:
            raise RuntimeError(
                f"{task}: top-level output allowlist mismatch: "
                f"missing={sorted(expected_names - actual_names)}, "
                f"extra={sorted(actual_names - expected_names)}"
            )

    for relative_directory, ignored in MANAGED_OUTPUT_DIRECTORIES.items():
        directory = ROOT / relative_directory
        expected_names = {
            Path(relative).name
            for relative in OUTPUT_ALLOWLIST
            if Path(relative).parent == Path(relative_directory)
        }
        actual_names = {
            path.name
            for path in directory.iterdir()
            if path.is_file() or path.is_symlink()
        }
        missing = expected_names - actual_names
        extra = actual_names - expected_names - ignored
        if missing or extra:
            raise RuntimeError(
                f"{relative_directory}: output allowlist mismatch: "
                f"missing={sorted(missing)}, extra={sorted(extra)}"
            )
    return paths


def describe(path: Path) -> dict:
    record = {
        "sha256": sha256(path),
        "bytes": path.stat().st_size,
    }
    if path.suffix == ".parquet":
        parquet = pq.ParquetFile(path)
        record["rows"] = parquet.metadata.num_rows
        record["schema"] = [
            {
                "name": field.name,
                "type": str(field.type),
                "nullable": field.nullable,
            }
            for field in parquet.schema_arrow
        ]
    elif path.suffix in {".h5", ".hdf5"}:
        with h5py.File(path) as handle:
            record["datasets"] = {
                name: {
                    "shape": list(dataset.shape),
                    "dtype": str(dataset.dtype),
                }
                for name, dataset in handle.items()
            }
    return record


def main() -> None:
    current = load_manifest()
    paths = validate_closed_outputs(current)
    records = {}
    for path in paths:
        records[path.relative_to(ROOT).as_posix()] = describe(path)
    manifest = {
        "sources": current["sources"],
        "outputs": records,
        "contracts": current["contracts"],
    }
    output = ROOT / "manifest.json"
    candidate = output.with_name(f".{output.name}.candidate-{os.getpid()}")
    if candidate.exists():
        raise FileExistsError(candidate)
    try:
        candidate.write_text(json.dumps(manifest, indent=2) + "\n")
        for verifier in ("verify_sources.py", "verify_outputs.py"):
            subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / verifier),
                    "--manifest",
                    str(candidate),
                ],
                check=True,
            )
        candidate.replace(output)
    finally:
        candidate.unlink(missing_ok=True)
    print(f"wrote {len(records)} fully verified output records to {output}")


if __name__ == "__main__":
    main()
