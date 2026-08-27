#!/usr/bin/env python3
from __future__ import annotations

import argparse
import ctypes
import errno
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import uuid
from pathlib import Path, PurePosixPath

import pyarrow.compute as pc
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
PROCESSING_REPOSITORY = "https://github.com/TaykhoomDalal/GLM-Tang-Processing"
PROCESSING_TREE_URL = f"{PROCESSING_REPOSITORY}/tree/main"
PROCESSING_MANIFEST_URL = f"{PROCESSING_REPOSITORY}/blob/main/manifest.json"
LEGACY_PROCESSING_REVISION_PLACEHOLDER = "PROCESSING_RELEASE_COMMIT"
SPLIT_FILES = {"train.parquet", "validation.parquet", "test.parquet"}
AT_FDCWD = -100
RENAME_NOREPLACE = 1
COPY_BLOCK_SIZE = 8 << 20


def hash_regular_file(path: Path) -> tuple[int, str]:
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    descriptor = os.open(path, flags)
    try:
        metadata = os.fstat(descriptor)
        if not stat.S_ISREG(metadata.st_mode):
            raise ValueError(f"release source is not a regular file: {path}")
        digest = hashlib.sha256()
        size = 0
        with os.fdopen(descriptor, "rb", closefd=False) as handle:
            for block in iter(lambda: handle.read(COPY_BLOCK_SIZE), b""):
                digest.update(block)
                size += len(block)
        return size, digest.hexdigest()
    finally:
        os.close(descriptor)


def expected_source(record: dict, relative: str) -> tuple[int, str]:
    size = record.get("bytes")
    digest = record.get("sha256")
    if (
        not isinstance(size, int)
        or size < 0
        or not isinstance(digest, str)
        or not re.fullmatch(r"[0-9a-f]{64}", digest)
    ):
        raise ValueError(f"invalid manifest output record: {relative}")
    return size, digest


def verify_source(path: Path, record: dict, relative: str) -> None:
    actual = hash_regular_file(path)
    if actual != expected_source(record, relative):
        raise AssertionError(f"{relative}: source differs from manifest")


def copy_verified_source(
    source: Path,
    target: Path,
    record: dict,
    relative: str,
) -> None:
    expected_size, expected_digest = expected_source(record, relative)
    target.parent.mkdir(parents=True, exist_ok=True)
    source_flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    source_descriptor = os.open(source, source_flags)
    try:
        metadata = os.fstat(source_descriptor)
        if not stat.S_ISREG(metadata.st_mode):
            raise ValueError(f"release source is not a regular file: {source}")
        target_descriptor = os.open(
            target,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL,
            0o444,
        )
        try:
            digest = hashlib.sha256()
            size = 0
            with (
                os.fdopen(source_descriptor, "rb", closefd=False) as input_handle,
                os.fdopen(target_descriptor, "wb", closefd=False) as output_handle,
            ):
                for block in iter(
                    lambda: input_handle.read(COPY_BLOCK_SIZE),
                    b"",
                ):
                    output_handle.write(block)
                    digest.update(block)
                    size += len(block)
                output_handle.flush()
                os.fsync(target_descriptor)
        finally:
            os.close(target_descriptor)
    except BaseException:
        target.unlink(missing_ok=True)
        raise
    finally:
        os.close(source_descriptor)

    try:
        if (size, digest.hexdigest()) != (expected_size, expected_digest):
            raise AssertionError(f"{relative}: copied source differs from manifest")
        if hash_regular_file(target) != (expected_size, expected_digest):
            raise AssertionError(f"{relative}: verified snapshot differs from manifest")
        verify_source(source, record, relative)
    except BaseException:
        target.unlink(missing_ok=True)
        raise


def release_definitions(
    manifest: dict,
) -> tuple[dict[str, str], dict[str, dict]]:
    contracts = manifest.get("contracts", {}).get("tasks")
    if not isinstance(contracts, dict) or not contracts:
        raise ValueError("manifest task contracts are missing")
    tasks = {task: f"{task}-glm-tang" for task in contracts}
    cagi = contracts.get("cagi-variant-effect", {}).get("configs")
    if not isinstance(cagi, dict) or not cagi:
        raise ValueError("manifest CAGI release configurations are missing")
    return tasks, cagi


def release_source_records(manifest: dict) -> dict[str, dict]:
    tasks, cagi_configs = release_definitions(manifest)
    relative_paths = set()
    contracts = manifest["contracts"]["tasks"]
    for task in tasks:
        if task == "cagi-variant-effect":
            continue
        configs = contracts[task].get("release_configs")
        if configs is None:
            relative_paths.add(f"{task}/data.parquet")
        else:
            relative_paths.update(
                f"{task}/{config['path']}" for config in configs.values()
            )
    relative_paths.update(
        f"cagi-variant-effect/{config['path']}"
        for config in cagi_configs.values()
    )
    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict) or not relative_paths.issubset(outputs):
        missing = sorted(relative_paths - set(outputs or {}))
        raise ValueError(f"release sources are missing from manifest outputs: {missing}")
    return {relative: outputs[relative] for relative in sorted(relative_paths)}


def snapshot_release_sources(
    root: Path,
    snapshot: Path,
    manifest: dict,
) -> dict[str, dict]:
    records = release_source_records(manifest)
    snapshot.mkdir(mode=0o700)
    for relative, record in records.items():
        copy_verified_source(
            root / relative,
            snapshot / relative,
            record,
            relative,
        )
    return records


def git_blob(revision: str, relative: str) -> bytes:
    path = PurePosixPath(relative)
    if path.is_absolute() or ".." in path.parts or str(path) != relative:
        raise ValueError(f"invalid repository-relative path: {relative}")
    result = subprocess.run(
        [
            "git",
            "-C",
            str(ROOT),
            "cat-file",
            "blob",
            f"{revision}:{relative}",
        ],
        check=False,
        capture_output=True,
    )
    if result.returncode:
        raise RuntimeError(
            f"cannot read {relative} from processing HEAD: "
            f"{result.stderr.decode(errors='replace').strip()}"
        )
    return result.stdout


def validate_card(data: bytes, task: str, source: str) -> None:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        raise AssertionError(f"{source}: card is not UTF-8") from error
    task_documentation = f"{PROCESSING_REPOSITORY}/blob/main/{task}/README.md"
    required_links = {
        PROCESSING_TREE_URL,
        task_documentation,
        PROCESSING_MANIFEST_URL,
    }
    missing = required_links - set(text.split())
    if missing:
        raise AssertionError(
            f"{source}: missing stable processing links {sorted(missing)}"
        )
    if LEGACY_PROCESSING_REVISION_PLACEHOLDER in text:
        raise AssertionError(
            f"{source}: contains the legacy processing revision placeholder"
        )
    if re.search(r"\b[0-9a-fA-F]{40}\b", text):
        raise AssertionError(f"{source}: contains an exact commit-sized hash")
    if f"{PROCESSING_REPOSITORY}/commit/" in text:
        raise AssertionError(f"{source}: contains a commit-specific processing URL")
    processing_refs = re.findall(
        rf"{re.escape(PROCESSING_REPOSITORY)}/(?:tree|blob)/([^/\s)]+)",
        text,
    )
    if any(reference != "main" for reference in processing_refs):
        raise AssertionError(f"{source}: contains a revision-specific processing URL")


def write_card(data: bytes, target: Path, task: str, source: str) -> None:
    validate_card(data, task, source)
    with target.open("xb") as handle:
        handle.write(data)


def split_release(
    relative: str,
    target: Path,
    snapshot: Path,
    record: dict,
) -> None:
    source = snapshot / relative
    verify_source(source, record, relative)
    table = pq.read_table(source)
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
    verify_source(source, record, relative)


def cagi_release(
    target: Path,
    snapshot: Path,
    records: dict[str, dict],
    configs: dict[str, dict],
) -> None:
    for config_name, config in configs.items():
        relative = f"cagi-variant-effect/{config['path']}"
        copy_verified_source(
            snapshot / relative,
            target / f"{config_name}.parquet",
            records[relative],
            relative,
        )


def expected_files(
    task: str,
    manifest: dict,
    cagi_configs: dict[str, dict],
) -> set[str]:
    if task == "cagi-variant-effect":
        payload = {f"{name}.parquet" for name in cagi_configs}
    else:
        configs = manifest["contracts"]["tasks"][task].get(
            "release_configs"
        )
        payload = (
            SPLIT_FILES
            if configs is None
            else {
                f"{config_name}/{filename}"
                for config_name in configs
                for filename in SPLIT_FILES
            }
        )
    return payload | {"README.md"}


def validate_staging(
    staging: Path,
    tasks: dict[str, str],
    cagi_configs: dict[str, dict],
    manifest: dict,
) -> None:
    if {path.name for path in staging.iterdir()} != set(tasks.values()):
        raise AssertionError("Hugging Face staging directories differ from allowlist")
    for task, directory in tasks.items():
        target = staging / directory
        actual = {
            path.relative_to(target).as_posix()
            for path in target.rglob("*")
            if path.is_file() or path.is_symlink()
        }
        expected = expected_files(task, manifest, cagi_configs)
        if actual != expected:
            raise AssertionError(
                f"{directory}: expected {sorted(expected)}, got {sorted(actual)}"
            )
        if any(
            not path.is_file() or path.is_symlink()
            for path in target.rglob("*")
            if not path.is_dir()
        ):
            raise AssertionError(f"{directory}: payload must contain regular files only")
        validate_card(
            (target / "README.md").read_bytes(),
            task,
            f"{directory}/README.md",
        )
        for path in target.rglob("*.parquet"):
            if pq.ParquetFile(path).metadata.num_rows <= 0:
                raise AssertionError(f"{path}: empty Parquet payload")


def parquet_hashes(staging: Path, tasks: dict[str, str]) -> dict[str, str]:
    return {
        path.relative_to(staging).as_posix(): hash_regular_file(path)[1]
        for directory in tasks.values()
        for path in sorted((staging / directory).rglob("*.parquet"))
        if path.suffix == ".parquet"
    }


def git_head(expected: str | None = None) -> str:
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
    if expected is not None and revision != expected:
        raise RuntimeError("processing HEAD changed during release staging")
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
    tasks: dict[str, str],
    cagi_configs: dict[str, dict],
    manifest: dict,
) -> None:
    if output.exists() or output.is_symlink():
        raise FileExistsError(
            "output appeared before publication; refusing to replace it"
        )
    validate_staging(staging, tasks, cagi_configs, manifest)
    if parquet_hashes(staging, tasks) != expected_parquet_hashes:
        raise AssertionError("staged Hugging Face Parquet hashes changed")
    atomic_rename_noreplace(staging, output)


def resolve_output(requested_output: Path) -> Path:
    requested_output = requested_output.expanduser()
    if requested_output.is_symlink():
        raise ValueError("output must not be a symlink")
    output = requested_output.resolve()
    reject_repository_output(output)
    return output


def stage_release(
    staging: Path,
    snapshot: Path,
    manifest: dict,
    records: dict[str, dict],
    cards: dict[str, bytes],
) -> tuple[dict[str, str], dict[str, str], dict[str, dict]]:
    tasks, cagi_configs = release_definitions(manifest)
    staging.mkdir()
    for task, directory in tasks.items():
        target = staging / directory
        target.mkdir()
        if task == "cagi-variant-effect":
            cagi_release(target, snapshot, records, cagi_configs)
        else:
            configs = manifest["contracts"]["tasks"][task].get(
                "release_configs"
            )
            if configs is None:
                relative = f"{task}/data.parquet"
                split_release(relative, target, snapshot, records[relative])
            else:
                for config_name, config in configs.items():
                    config_target = target / config_name
                    config_target.mkdir()
                    relative = f"{task}/{config['path']}"
                    split_release(
                        relative,
                        config_target,
                        snapshot,
                        records[relative],
                    )
        write_card(
            cards[task],
            target / "README.md",
            task,
            f"HEAD:{task}/HF_DATASET_CARD.md",
        )
    validate_staging(staging, tasks, cagi_configs, manifest)
    return parquet_hashes(staging, tasks), tasks, cagi_configs


def build_release(output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    workspace = output.parent / f".{output.name}.workspace-{uuid.uuid4().hex}"
    workspace.mkdir(mode=0o700)
    staging = workspace / "release"
    snapshot = workspace / "verified-sources"
    try:
        head = git_head()
        manifest_bytes = git_blob(head, "manifest.json")
        manifest = json.loads(manifest_bytes)
        tasks, _ = release_definitions(manifest)
        cards = {
            task: git_blob(head, f"{task}/HF_DATASET_CARD.md")
            for task in tasks
        }
        for task, data in cards.items():
            validate_card(data, task, f"HEAD:{task}/HF_DATASET_CARD.md")

        manifest_path = workspace / "manifest.json"
        manifest_path.write_bytes(manifest_bytes)
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts/verify_outputs.py"),
                "--manifest",
                str(manifest_path),
            ],
            check=True,
        )
        git_head(head)

        records = snapshot_release_sources(ROOT, snapshot, manifest)
        staged_hashes, tasks, cagi_configs = stage_release(
            staging,
            snapshot,
            manifest,
            records,
            cards,
        )
        git_head(head)
        publish(
            staging,
            output,
            staged_hashes,
            tasks,
            cagi_configs,
            manifest,
        )
    finally:
        if workspace.exists():
            shutil.rmtree(workspace)
    print(f"built six cards-plus-Parquet Hugging Face releases under {output}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build_release(resolve_output(args.output))


if __name__ == "__main__":
    main()
