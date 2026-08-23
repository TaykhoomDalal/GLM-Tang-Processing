#!/usr/bin/env python3
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.common import load_manifest, sha256


def output_paths(manifest: dict) -> list[Path]:
    paths = []
    contracts = manifest["contracts"]["tasks"]
    for task in contracts:
        paths.extend(sorted((ROOT / task).glob("data*.parquet")))
    paths.extend(sorted((ROOT / "lenti-mpra/processed_data").glob("*.h5")))
    paths.extend(sorted((ROOT / "chip-seq/processed_data").glob("*.h5")))
    paths.append(
        ROOT
        / "chip-seq/processed_data/coordinate_recovery/coordinates_hg38.parquet"
    )
    paths.append(
        ROOT
        / "chip-seq/processed_data/coordinate_recovery/source_candidates.parquet"
    )
    notebook_window = contracts["cagi-variant-effect"]["notebook_window_length"]
    notebook_root = ROOT / f"cagi-variant-effect/processed_data/{notebook_window}"
    paths.extend(
        [
            ROOT / "cagi-variant-effect/processed_data/combined_cagi.bed_like.tsv",
            notebook_root / "cagi.bed",
            notebook_root / "cagi.fa",
            notebook_root / "final_cagi_metadata.csv",
            notebook_root / "CAGI_onehot.h5",
            ROOT
            / "cagi-variant-effect/processed_data/liftover/coordinates_hg38.parquet",
        ]
    )
    paths.extend(sorted((ROOT / "alternative-splicing/processed_data").glob("*.h5")))
    paths.extend(sorted((ROOT / "insert-seq/processed_data").glob("*.h5")))
    paths.extend(sorted((ROOT / "eclip-seq/processed_data").glob("*.h5")))
    paths.append(
        ROOT
        / "eclip-seq/processed_data/coordinate_recovery/coordinates_hg38.parquet"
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
    records = {}
    for path in output_paths(current):
        if not path.exists():
            raise FileNotFoundError(path)
        records[path.relative_to(ROOT).as_posix()] = describe(path)
    manifest = {
        "sources": current["sources"],
        "outputs": records,
        "contracts": current["contracts"],
    }
    output = ROOT / "manifest.json"
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(manifest, indent=2) + "\n")
    temporary.replace(output)
    print(f"wrote {len(records)} output records to {output}")


if __name__ == "__main__":
    main()
