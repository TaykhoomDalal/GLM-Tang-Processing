#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from common import sha256


TASKS = {
    "lenti-mpra": "lenti-mpra-glm-tang",
    "chip-seq": "chip-seq-glm-tang",
    "cagi-variant-effect": "cagi-variant-effect-glm-tang",
    "alternative-splicing": "alternative-splicing-glm-tang",
    "insert-seq": "insert-seq-glm-tang",
    "eclip-seq": "eclip-seq-glm-tang",
}


def copy(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    shutil.copyfile(source, temporary)
    temporary.replace(target)


def schema(path: Path) -> list[dict]:
    return [
        {
            "name": field.name,
            "type": str(field.type),
            "nullable": field.nullable,
        }
        for field in pq.read_schema(path)
    ]


def record(path: Path) -> dict:
    return {
        "path": path.name,
        "rows": pq.ParquetFile(path).metadata.num_rows,
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
        "schema": schema(path),
    }


def clean_parquets(directory: Path) -> None:
    for path in directory.glob("*.parquet"):
        path.unlink()


def split_release(task: str, target: Path) -> dict:
    table = pq.read_table(ROOT / task / "data.parquet")
    outputs = {}
    for value, filename in (
        ("train", "train.parquet"),
        ("val", "validation.parquet"),
        ("test", "test.parquet"),
    ):
        path = target / filename
        temporary = path.with_suffix(path.suffix + ".tmp")
        pq.write_table(
            table.filter(pc.equal(table["split"], value)),
            temporary,
            compression="zstd",
        )
        temporary.replace(path)
        outputs[value] = record(path)
    return outputs


def cagi_release(target: Path) -> dict:
    sources = {
        "paper-230": ROOT / "cagi-variant-effect/data.parquet",
        "all-230": ROOT / "cagi-variant-effect/data-230-all.parquet",
        "all-512": ROOT / "cagi-variant-effect/data-512-all.parquet",
        "all-998": ROOT / "cagi-variant-effect/data-998-all.parquet",
        "all-4096": ROOT / "cagi-variant-effect/data-4096-all.parquet",
        "all-5994": ROOT / "cagi-variant-effect/data-5994-all.parquet",
    }
    outputs = {}
    for config, source in sources.items():
        path = target / f"{config}.parquet"
        copy(source, path)
        outputs[config] = record(path)
    return outputs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    subprocess.run(
        [sys.executable, str(ROOT / "scripts/verify_outputs.py")],
        check=True,
    )
    commit = subprocess.check_output(
        ["git", "-C", str(ROOT), "rev-parse", "HEAD"],
        text=True,
    ).strip()
    if subprocess.run(
        ["git", "-C", str(ROOT), "diff", "HEAD", "--quiet", "--"],
        check=False,
    ).returncode:
        raise RuntimeError("processing repository has staged or unstaged modifications")

    source_manifest = json.loads((ROOT / "source_checksums.json").read_text())
    for task, directory in TASKS.items():
        target = args.output / directory
        target.mkdir(parents=True, exist_ok=True)
        clean_parquets(target)
        files = (
            cagi_release(target)
            if task == "cagi-variant-effect"
            else split_release(task, target)
        )
        copy(ROOT / task / "HF_DATASET_CARD.md", target / "README.md")
        manifest = {
            "processing_repository": "TaykhoomDalal/GLM-Tang-Processing",
            "processing_commit": commit,
            "paper_doi": "10.1186/s13059-025-03674-8",
            "source_manifest_sha256": sha256(ROOT / "source_checksums.json"),
            "task_contract_sha256": sha256(ROOT / "task_contracts.json"),
            "files": files,
        }
        temporary = target / "release_manifest.json.tmp"
        temporary.write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n"
        )
        temporary.replace(target / "release_manifest.json")
    print(f"built six verified Hugging Face releases under {args.output}")


if __name__ == "__main__":
    main()
