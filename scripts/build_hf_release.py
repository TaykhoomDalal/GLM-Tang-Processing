#!/usr/bin/env python3
from __future__ import annotations

import argparse
import ctypes
import errno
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
PROCESSING_REPOSITORY = "https://github.com/TaykhoomDalal/GLM-Tang-Processing"
PROCESSING_TREE_URL = f"{PROCESSING_REPOSITORY}/tree/main"
PROCESSING_MANIFEST_URL = f"{PROCESSING_REPOSITORY}/blob/main/manifest.json"
LEGACY_PROCESSING_REVISION_PLACEHOLDER = "PROCESSING_RELEASE_COMMIT"
AT_FDCWD = -100
RENAME_NOREPLACE = 1


def copy(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    shutil.copyfile(source, temporary)
    temporary.replace(target)


def validate_card(path: Path, task: str) -> str:
    task_documentation = f"{PROCESSING_REPOSITORY}/blob/main/{task}/README.md"
    required_links = {
        PROCESSING_TREE_URL,
        task_documentation,
        PROCESSING_MANIFEST_URL,
    }
    text = path.read_text()
    missing = required_links - set(text.split())
    if missing:
        raise AssertionError(
            f"{path}: missing stable processing links {sorted(missing)}"
        )
    if LEGACY_PROCESSING_REVISION_PLACEHOLDER in text:
        raise AssertionError(
            f"{path}: contains the legacy processing revision placeholder"
        )
    if re.search(r"\b[0-9a-fA-F]{40}\b", text):
        raise AssertionError(f"{path}: contains an exact commit-sized hash")
    if f"{PROCESSING_REPOSITORY}/commit/" in text:
        raise AssertionError(f"{path}: contains a commit-specific processing URL")
    processing_refs = re.findall(
        rf"{re.escape(PROCESSING_REPOSITORY)}/(?:tree|blob)/([^/\s)]+)",
        text,
    )
    if any(reference != "main" for reference in processing_refs):
        raise AssertionError(f"{path}: contains a revision-specific processing URL")
    return text


def write_card(source: Path, target: Path, task: str) -> None:
    text = validate_card(source, task)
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
        validate_card(target / "README.md", task)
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


def git_head() -> str:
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
    if output.exists() or output.is_symlink():
        raise FileExistsError(
            "output must not exist; use a fresh disposable publication path"
        )
    if any(
        (parent / ".git").exists() or (parent / ".git").is_symlink()
        for parent in output.parents
    ):
        raise ValueError("output must not be inside a Git repository")


def atomic_rename_noreplace(source: Path, target: Path) -> None:
    if sys.platform != "linux":
        raise RuntimeError(
            "atomic no-replace publication requires Linux renameat2; "
            "refusing an unsafe rename fallback"
        )
    library = ctypes.CDLL(None, use_errno=True)
    try:
        renameat2 = library.renameat2
    except AttributeError as error:
        raise RuntimeError(
            "Linux renameat2 is unavailable; refusing an unsafe rename fallback"
        ) from error
    renameat2.argtypes = (
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_uint,
    )
    renameat2.restype = ctypes.c_int
    ctypes.set_errno(0)
    result = renameat2(
        AT_FDCWD,
        os.fsencode(source),
        AT_FDCWD,
        os.fsencode(target),
        RENAME_NOREPLACE,
    )
    if result == 0:
        return
    error_number = ctypes.get_errno()
    if error_number in {errno.EEXIST, errno.ENOTEMPTY}:
        raise FileExistsError(
            error_number,
            "publication target already exists",
            str(target),
        )
    unsupported = {
        errno.ENOSYS,
        errno.EINVAL,
        getattr(errno, "EOPNOTSUPP", errno.EINVAL),
    }
    if error_number in unsupported:
        raise RuntimeError(
            "renameat2 RENAME_NOREPLACE is unsupported; "
            "refusing an unsafe rename fallback"
        ) from OSError(error_number, os.strerror(error_number), str(target))
    raise OSError(error_number, os.strerror(error_number), str(target))


def publish(
    staging: Path,
    output: Path,
    expected_parquet_hashes: dict[str, str],
) -> None:
    if output.exists() or output.is_symlink():
        raise FileExistsError(
            "output appeared before publication; refusing to replace it"
        )
    validate_staging(staging)
    if parquet_hashes(staging) != expected_parquet_hashes:
        raise AssertionError("staged Hugging Face Parquet hashes changed")
    atomic_rename_noreplace(staging, output)


def resolve_output(requested_output: Path) -> Path:
    requested_output = requested_output.expanduser()
    if requested_output.is_symlink():
        raise ValueError("output must not be a symlink")
    output = requested_output.resolve()
    reject_repository_output(output)
    return output


def build_release(output: Path) -> None:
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
                task,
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
    head = git_head()
    subprocess.run(
        [sys.executable, str(ROOT / "scripts/verify_outputs.py")],
        check=True,
    )
    if git_head() != head:
        raise RuntimeError("processing HEAD changed during release verification")
    build_release(output)


if __name__ == "__main__":
    main()
