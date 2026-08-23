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
from scripts.common import load_manifest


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


def git_revision(allow_dirty: bool) -> tuple[str, bool]:
    dirty = bool(
        subprocess.run(
            ["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=all"],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
    )
    if dirty and not allow_dirty:
        raise RuntimeError(
            "processing repository has staged, unstaged, or untracked modifications; "
            "commit them or pass --allow-dirty for local validation only"
        )
    if dirty:
        return PROCESSING_REVISION_PLACEHOLDER, True
    revision = subprocess.run(
        ["git", "-C", str(ROOT), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise AssertionError("git did not return a full commit hash")
    return revision, False


def reject_repository_output(output: Path) -> None:
    if output == ROOT or ROOT.is_relative_to(output):
        raise ValueError("output must not be the processing repository or its parent")
    if output.exists() and not output.is_dir():
        raise ValueError("output must be a directory")
    if output.exists() and any(path.name == ".git" for path in output.rglob(".git")):
        raise ValueError(
            "output contains a Git repository; use a disposable staging directory"
        )


def publish(staging: Path, output: Path) -> None:
    backup = output.parent / f".{output.name}.previous-{os.getpid()}"
    if backup.exists():
        raise FileExistsError(backup)
    moved_existing = False
    if output.exists():
        output.replace(backup)
        moved_existing = True
    try:
        staging.replace(output)
    except Exception:
        if moved_existing and not output.exists():
            backup.replace(output)
        raise
    if moved_existing:
        shutil.rmtree(backup)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--allow-dirty",
        action="store_true",
        help="allow a local validation build and retain the revision placeholder",
    )
    args = parser.parse_args()

    subprocess.run(
        [sys.executable, str(ROOT / "scripts/verify_outputs.py")],
        check=True,
    )
    revision, placeholder_retained = git_revision(args.allow_dirty)

    requested_output = args.output.expanduser()
    if requested_output.is_symlink():
        raise ValueError("output must not be a symlink")
    output = requested_output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    reject_repository_output(output)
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
        publish(staging, output)
    finally:
        if staging.exists():
            shutil.rmtree(staging)

    print(f"built six cards-plus-Parquet Hugging Face releases under {output}")
    if placeholder_retained:
        print(
            "local validation only: cards retain PROCESSING_RELEASE_COMMIT; "
            "rebuild from the clean release commit before publishing"
        )


if __name__ == "__main__":
    main()
