#!/usr/bin/env python3
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from common import sha256


def output_paths() -> list[Path]:
    paths = []
    for task in (
        "lenti-mpra",
        "chip-seq",
        "cagi-variant-effect",
        "alternative-splicing",
        "insert-seq",
        "eclip-seq",
    ):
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
    paths.extend(
        [
            ROOT / "cagi-variant-effect/processed_data/combined_cagi.bed_like.tsv",
            ROOT / "cagi-variant-effect/processed_data/4096/cagi.bed",
            ROOT / "cagi-variant-effect/processed_data/4096/cagi.fa",
            ROOT
            / "cagi-variant-effect/processed_data/4096/final_cagi_metadata.csv",
            ROOT / "cagi-variant-effect/processed_data/4096/CAGI_onehot.h5",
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
    manifest = {}
    for path in output_paths():
        if not path.exists():
            raise FileNotFoundError(path)
        manifest[path.relative_to(ROOT).as_posix()] = describe(path)
    output = ROOT / "output_manifest.json"
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    temporary.replace(output)
    print(f"wrote {len(manifest)} output records to {output}")


if __name__ == "__main__":
    main()
