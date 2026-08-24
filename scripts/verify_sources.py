#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import sys
import tarfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.common import chip_peak_sources, load_manifest


ARCHIVE_PREFIXES = {
    "data/lenti_MPRA/": ROOT / "lenti-mpra/input_data",
    "data/chip/": ROOT / "chip-seq/input_data",
    "data/CAGI/raw/": ROOT / "cagi-variant-effect/input_data/raw",
    "data/alternative_splicing/": ROOT / "alternative-splicing/input_data",
    "data/RNAenlong/": ROOT / "insert-seq/input_data",
    "data/eclip/": ROOT / "eclip-seq/input_data",
}


def digest(path: Path, algorithm: str) -> str:
    checksum = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def compare_member(archive_file, local_path: Path, size: int) -> None:
    if local_path.stat().st_size != size:
        raise AssertionError(f"size differs from Tang archive: {local_path}")
    with local_path.open("rb") as local:
        for archived_chunk in iter(lambda: archive_file.read(1024 * 1024), b""):
            if local.read(len(archived_chunk)) != archived_chunk:
                raise AssertionError(f"content differs from Tang archive: {local_path}")
        if local.read(1):
            raise AssertionError(f"extra content after Tang archive member: {local_path}")


def verify_checksums(manifest: dict) -> None:
    sources = manifest["sources"]
    for relative, expected in sources.items():
        path = ROOT / relative
        actual = digest(path, expected["algorithm"])
        if actual != expected["digest"]:
            raise AssertionError(
                f"{relative}: expected {expected['digest']}, got {actual}"
            )


def verify_tang_inputs() -> None:
    seen = {prefix: set() for prefix in ARCHIVE_PREFIXES}
    archive_path = ROOT / "reference_data/benchmark-data.tar.gz"
    with tarfile.open(archive_path, "r:gz") as archive:
        for member in archive:
            name = member.name.removeprefix("./")
            if not member.isfile() or name.endswith("/.DS_Store"):
                continue
            for prefix, local_root in ARCHIVE_PREFIXES.items():
                if name.startswith(prefix):
                    relative = name.removeprefix(prefix)
                    local_path = local_root / relative
                    extracted = archive.extractfile(member)
                    if extracted is None:
                        raise AssertionError(f"cannot read Tang archive member: {name}")
                    compare_member(extracted, local_path, member.size)
                    seen[prefix].add(relative)
                    break
    for prefix, local_root in ARCHIVE_PREFIXES.items():
        actual = {
            path.relative_to(local_root).as_posix()
            for path in local_root.rglob("*")
            if path.is_file() and path.name != ".DS_Store"
        }
        if actual != seen[prefix]:
            raise AssertionError(
                f"{local_root}: files differ from Tang archive; "
                f"missing={sorted(seen[prefix] - actual)}, extra={sorted(actual - seen[prefix])}"
            )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=ROOT / "manifest.json")
    args = parser.parse_args()
    manifest = load_manifest(args.manifest)
    chip_peak_sources(manifest)
    verify_checksums(manifest)
    verify_tang_inputs()
    print("manifest source checksums and Tang archive inputs match")


if __name__ == "__main__":
    main()
