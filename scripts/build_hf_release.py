#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.common import load_manifest, sha256


MANIFEST = load_manifest()
TASKS = {
    task: f"{task}-glm-tang"
    for task in MANIFEST["contracts"]["tasks"]
}
SPLIT_FILES = {"train.parquet", "validation.parquet", "test.parquet"}
CAGI_CONFIGS = MANIFEST["contracts"]["tasks"]["cagi-variant-effect"]["configs"]
PROCESSING_REVISION_PLACEHOLDER = "PROCESSING_RELEASE_COMMIT"


def copy(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    shutil.copyfile(source, temporary)
    temporary.replace(target)


def write_card(source: Path, target: Path, revision: str) -> None:
    text = source.read_text()
    if PROCESSING_REVISION_PLACEHOLDER not in text:
        raise AssertionError(f"{source}: missing processing revision placeholder")
    text = text.replace(PROCESSING_REVISION_PLACEHOLDER, revision)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.write_text(text)
    temporary.replace(target)


def split_release(task: str, target: Path) -> None:
    table = pq.read_table(ROOT / task / "data.parquet")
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


def cagi_release(target: Path) -> None:
    for config_name, config in CAGI_CONFIGS.items():
        copy(
            ROOT / "cagi-variant-effect" / config["path"],
            target / f"{config_name}.parquet",
        )


def expected_files(task: str) -> set[str]:
    payload = (
        {f"{name}.parquet" for name in CAGI_CONFIGS}
        if task == "cagi-variant-effect"
        else SPLIT_FILES
    )
    return payload | {"README.md"}


def validate_staging(staging: Path) -> None:
    if {path.name for path in staging.iterdir()} != set(TASKS.values()):
        raise AssertionError("Hugging Face staging directories differ from allowlist")
    for task, directory in TASKS.items():
        target = staging / directory
        actual = {path.name for path in target.iterdir()}
        expected = expected_files(task)
        if actual != expected:
            raise AssertionError(
                f"{directory}: expected {sorted(expected)}, got {sorted(actual)}"
            )
        if any(not path.is_file() or path.is_symlink() for path in target.iterdir()):
            raise AssertionError(f"{directory}: payload must contain regular files only")
        for path in target.glob("*.parquet"):
            if pq.ParquetFile(path).metadata.num_rows <= 0:
                raise AssertionError(f"{path}: empty Parquet payload")


def parquet_hashes(staging: Path) -> dict[str, str]:
    return {
        path.relative_to(staging).as_posix(): sha256(path)
        for directory in TASKS.values()
        for path in sorted((staging / directory).iterdir())
        if path.suffix == ".parquet"
    }


def git_revision() -> str:
    dirty = bool(
        subprocess.run(
            ["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=all"],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
    )
    if dirty:
        raise RuntimeError(
            "processing repository must be clean at HEAD before building a release"
        )
    revision = subprocess.run(
        ["git", "-C", str(ROOT), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise AssertionError("git did not return a full commit hash")
    return revision


def reject_repository_output(output: Path) -> None:
    if output == ROOT or output in ROOT.parents or ROOT in output.parents:
        raise ValueError(
            "output must be outside and must not contain the processing repository"
        )
    if output.exists() and not output.is_dir():
        raise ValueError("output must be a directory")
    if output.exists() and any(path.name == ".git" for path in output.rglob(".git")):
        raise ValueError(
            "output contains a Git repository; use a disposable staging directory"
        )


def publish(
    staging: Path,
    output: Path,
    expected_parquet_hashes: dict[str, str],
) -> None:
    backup = output.parent / f".{output.name}.previous-{os.getpid()}"
    if backup.exists():
        raise FileExistsError(backup)
    moved_existing = False
    if output.exists():
        output.replace(backup)
        moved_existing = True
    try:
        staging.replace(output)
        validate_staging(output)
        actual_hashes = parquet_hashes(output)
        if actual_hashes != expected_parquet_hashes:
            raise AssertionError("published Hugging Face Parquet hashes changed")
    except Exception:
        if output.exists():
            shutil.rmtree(output)
        if moved_existing and not output.exists():
            backup.replace(output)
        raise
    if moved_existing:
        shutil.rmtree(backup)


def resolve_output(requested_output: Path) -> Path:
    requested_output = requested_output.expanduser()
    if requested_output.is_symlink():
        raise ValueError("output must not be a symlink")
    output = requested_output.resolve()
    reject_repository_output(output)
    return output


def build_release(output: Path, revision: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    staging = output.parent / f".{output.name}.staging-{os.getpid()}"
    if staging.exists():
        raise FileExistsError(staging)
    staging.mkdir()
    try:
        for task, directory in TASKS.items():
            target = staging / directory
            target.mkdir()
            if task == "cagi-variant-effect":
                cagi_release(target)
            else:
                split_release(task, target)
            write_card(
                ROOT / task / "HF_DATASET_CARD.md",
                target / "README.md",
                revision,
            )
        validate_staging(staging)
        staged_hashes = parquet_hashes(staging)
        publish(staging, output, staged_hashes)
    finally:
        if staging.exists():
            shutil.rmtree(staging)
    print(f"built six cards-plus-Parquet Hugging Face releases under {output}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    output = resolve_output(args.output)
    revision = git_revision()
    subprocess.run(
        [sys.executable, str(ROOT / "scripts/verify_outputs.py")],
        check=True,
    )
    if git_revision() != revision:
        raise RuntimeError("processing HEAD changed during release verification")
    build_release(output, revision)


if __name__ == "__main__":
    main()
