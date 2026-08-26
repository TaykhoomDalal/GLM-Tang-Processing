#!/usr/bin/env python3
from __future__ import annotations

import gzip
import hashlib
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request
from pathlib import Path

from pyfaidx import Fasta


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.common import chip_peak_sources, load_manifest


MANIFEST = load_manifest()
SOURCES = MANIFEST["sources"]
CHIP_PEAK_SOURCES = chip_peak_sources(MANIFEST)
DOWNLOAD_TIMEOUT_SECONDS = 120
DOWNLOAD_ATTEMPTS = 4
RETRY_BACKOFF_SECONDS = 2
DOWNLOADS = {
    "reference_data/benchmark-data.tar.gz": (
        "https://zenodo.org/api/records/11583224/files/data.tar.gz/content"
    ),
    "reference_data/hg19.fa.gz": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz"
    ),
    "reference_data/hg38.fa.gz": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz"
    ),
    "reference_data/hg19ToHg38.over.chain.gz": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/"
        "hg19ToHg38.over.chain.gz"
    ),
    "lenti-mpra/raw_data/Table S3 - large-scale lib design.xlsx": (
        "https://zenodo.org/api/records/10558183/files/"
        "Table%20S3%20-%20large-scale%20lib%20design.xlsx/content"
    ),
    "lenti-mpra/raw_data/Table S6 - folds and performance.xlsx": (
        "https://zenodo.org/api/records/10558183/files/"
        "Table%20S6%20-%20folds%20and%20performance.xlsx/content"
    ),
    "chip-seq/raw_data/gradient_correction.zip": (
        "https://zenodo.org/api/records/7011631/files/"
        "gradient_correction.zip/content"
    ),
    "chip-seq/raw_data/Majdandzic_Table_S1.pdf": (
        "https://static-content.springer.com/esm/"
        "art%3A10.1186%2Fs13059-023-02956-3/"
        "MediaObjects/13059_2023_2956_MOESM1_ESM.pdf"
    ),
    "alternative-splicing/raw_data/gtex_psi.csv.gz": (
        "https://raw.githubusercontent.com/gagneurlab/mtsplice/"
        "8cef8d202cee5d864786bf5a7610ce8527c6e3cc/data/gtex_psi.csv.gz"
    ),
    "alternative-splicing/raw_data/ascot_gtex_test.csv.gz": (
        "https://raw.githubusercontent.com/gagneurlab/mtsplice/"
        "8cef8d202cee5d864786bf5a7610ce8527c6e3cc/"
        "data/ascot_gtex_test.csv.gz"
    ),
    "alternative-splicing/raw_data/test_ascot_performance.h5": (
        "https://raw.githubusercontent.com/gagneurlab/mtsplice/"
        "8cef8d202cee5d864786bf5a7610ce8527c6e3cc/"
        "data/test_ascot_performance.h5"
    ),
    "insert-seq/raw_data/GSE178230_HV20220110_normalized_WTscreens.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178230/suppl/"
        "GSE178230_HV20220110_normalized_WTscreens.txt.gz"
    ),
    "insert-seq/raw_data/GSE178230_sequence_inread_full.fa.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178230/suppl/"
        "GSE178230_sequence_inread_full.fa.gz"
    ),
    "insert-seq/raw_data/"
    "GSE178230_sequences_unspliced_spliced_pooleddata.fa.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178230/suppl/"
        "GSE178230_sequences_unspliced_spliced_pooleddata.fa.gz"
    ),
    "insert-seq/raw_data/Supplementary_tables.xlsx": (
        "https://static-content.springer.com/esm/"
        "art%3A10.1038%2Fs41594-022-00785-9/"
        "MediaObjects/41594_2022_785_MOESM3_ESM.xlsx"
    ),
}
CAGI_FILES = {
    "GSM3604135": "F9",
    "GSM3604144": "LDLR",
    "GSM3604148": "PKLR",
    "GSM3604152": "SORT1",
}
ARCHIVE_PREFIXES = {
    "data/lenti_MPRA/": ROOT / "lenti-mpra/input_data",
    "data/chip/": ROOT / "chip-seq/input_data",
    "data/CAGI/raw/": ROOT / "cagi-variant-effect/input_data/raw",
    "data/alternative_splicing/": ROOT / "alternative-splicing/input_data",
    "data/RNAenlong/": ROOT / "insert-seq/input_data",
    "data/eclip/": ROOT / "eclip-seq/input_data",
}


def expected_checksum(path: Path) -> dict[str, str]:
    relative = path.relative_to(ROOT).as_posix()
    if relative not in SOURCES:
        raise RuntimeError(f"missing pinned checksum for {relative}")
    return SOURCES[relative]


def download(url: str, path: Path, accept: str | None = None) -> None:
    if path.exists() and checksum_matches(path):
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    headers = {"User-Agent": "GLM-Tang-Processing/1.0"}
    if accept:
        headers["Accept"] = accept
    for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
        temporary.unlink(missing_ok=True)
        try:
            request = urllib.request.Request(url, headers=headers)
            with (
                urllib.request.urlopen(
                    request,
                    timeout=DOWNLOAD_TIMEOUT_SECONDS,
                ) as source,
                temporary.open("wb") as target,
            ):
                shutil.copyfileobj(source, target)
            if not checksum_matches(temporary, expected_path=path):
                raise RuntimeError(f"downloaded checksum mismatch: {path}")
            temporary.replace(path)
            return
        except (OSError, RuntimeError, urllib.error.URLError) as error:
            temporary.unlink(missing_ok=True)
            if attempt == DOWNLOAD_ATTEMPTS:
                raise RuntimeError(
                    f"download failed after {DOWNLOAD_ATTEMPTS} attempts: {url}"
                ) from error
            delay = RETRY_BACKOFF_SECONDS * 2 ** (attempt - 1)
            print(
                f"download attempt {attempt}/{DOWNLOAD_ATTEMPTS} failed for "
                f"{path.relative_to(ROOT)}; retrying in {delay}s: {error}",
                file=sys.stderr,
            )
            time.sleep(delay)


def checksum_matches(path: Path, expected_path: Path | None = None) -> bool:
    expected = expected_checksum(expected_path or path)
    digest = hashlib.new(expected["algorithm"])
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest() == expected["digest"]


def decompress(source: Path, target: Path) -> None:
    if target.exists() and checksum_matches(target):
        return
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    try:
        with gzip.open(source, "rb") as compressed, temporary.open("wb") as output:
            shutil.copyfileobj(compressed, output)
        if not checksum_matches(temporary, expected_path=target):
            raise RuntimeError(f"decompressed checksum mismatch: {target}")
        temporary.replace(target)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def extract_benchmark_inputs(archive_path: Path) -> None:
    with tarfile.open(archive_path, "r:gz") as archive:
        for member in archive:
            name = member.name.removeprefix("./")
            if not member.isfile() or name.endswith("/.DS_Store"):
                continue
            for prefix, local_root in ARCHIVE_PREFIXES.items():
                if not name.startswith(prefix):
                    continue
                target = local_root / name.removeprefix(prefix)
                resolved_root = local_root.resolve()
                resolved_target = target.resolve()
                if not resolved_target.is_relative_to(resolved_root):
                    raise RuntimeError(f"unsafe archive member: {name}")
                if target.exists():
                    break
                target.parent.mkdir(parents=True, exist_ok=True)
                source = archive.extractfile(member)
                if source is None:
                    raise RuntimeError(f"cannot read archive member: {name}")
                temporary = target.with_suffix(target.suffix + ".tmp")
                with temporary.open("wb") as output:
                    shutil.copyfileobj(source, output)
                temporary.replace(target)
                break


def download_cagi() -> None:
    root = ROOT / "cagi-variant-effect/raw_data"
    for accession, element in CAGI_FILES.items():
        directory = f"{accession[:7]}nnn"
        base = (
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/"
            f"{directory}/{accession}/suppl"
        )
        for suffix in ("fa.gz", "variants.txt.gz"):
            filename = f"{accession}_{element}.{suffix}"
            download(f"{base}/{filename}", root / filename)


def download_chip_beds() -> None:
    records = list(CHIP_PEAK_SOURCES["positive_files"].values()) + [
        CHIP_PEAK_SOURCES["negative_file"]
    ]
    for record in records:
        accession = record["accession"]
        download(
            f"https://www.encodeproject.org/files/{accession}/"
            f"@@download/{accession}.bed.gz",
            ROOT / record["path"],
        )


def main() -> None:
    for relative, url in DOWNLOADS.items():
        download(url, ROOT / relative)
    download_cagi()
    download_chip_beds()
    extract_benchmark_inputs(ROOT / "reference_data/benchmark-data.tar.gz")
    for name in ("hg19", "hg38"):
        fasta = ROOT / f"reference_data/{name}.fa"
        decompress(fasta.with_suffix(".fa.gz"), fasta)
        Fasta(str(fasta))
    decompress(
        ROOT / "reference_data/hg19ToHg38.over.chain.gz",
        ROOT / "reference_data/hg19ToHg38.over.chain",
    )
    subprocess.run(
        [sys.executable, str(ROOT / "scripts/verify_sources.py")],
        check=True,
    )
    print("downloaded task inputs and reference data")


if __name__ == "__main__":
    main()
