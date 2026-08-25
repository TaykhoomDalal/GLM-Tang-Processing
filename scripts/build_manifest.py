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
from scripts.common import (
    INTERMEDIATE_ALLOWLIST,
    OUTPUT_ALLOWLIST,
    load_manifest,
    sha256,
)


def managed_relative_paths(manifest: dict) -> set[str]:
    managed = set()
    for task in manifest["contracts"]["tasks"]:
        task_root = ROOT / task
        for path in task_root.iterdir():
            if (
                (path.is_file() or path.is_symlink())
                and path.name.startswith("data")
                and path.suffix == ".parquet"
            ):
                managed.add(path.relative_to(ROOT).as_posix())

        processed = task_root / "processed_data"
        if processed.is_file() or processed.is_symlink():
            managed.add(processed.relative_to(ROOT).as_posix())
            continue
        if not processed.exists():
            continue
        for path in processed.rglob("*"):
            if path.is_file() or path.is_symlink():
                managed.add(path.relative_to(ROOT).as_posix())
    return managed


def validate_closed_outputs(manifest: dict) -> tuple[list[Path], list[Path]]:
    expected = set(OUTPUT_ALLOWLIST)
    intermediates = set(INTERMEDIATE_ALLOWLIST)
    if expected & intermediates:
        raise AssertionError("output and intermediate allowlists overlap")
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

    intermediate_paths = [ROOT / relative for relative in INTERMEDIATE_ALLOWLIST]
    for path in intermediate_paths:
        if not path.is_file() or path.is_symlink():
            raise FileNotFoundError(f"missing regular intermediate file: {path}")

    actual = managed_relative_paths(manifest)
    missing = (expected | intermediates) - actual
    extra = actual - expected - intermediates
    if missing or extra:
        raise RuntimeError(
            "managed output closure mismatch: "
            f"missing={sorted(missing)}, extra={sorted(extra)}"
        )
    return paths, intermediate_paths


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
    paths, intermediate_paths = validate_closed_outputs(current)
    records = {}
    for path in paths:
        records[path.relative_to(ROOT).as_posix()] = describe(path)
    intermediate_records = {}
    for path in intermediate_paths:
        intermediate_records[path.relative_to(ROOT).as_posix()] = describe(path)
    manifest = {
        "sources": current["sources"],
        "outputs": records,
        "intermediates": intermediate_records,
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
    print(
        f"wrote {len(records)} output and {len(intermediate_records)} "
        f"intermediate records to {output}"
    )


if __name__ == "__main__":
    main()
