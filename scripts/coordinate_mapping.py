"""Shared exact-alignment and liftover helpers."""

from __future__ import annotations

import os
import subprocess
from collections import defaultdict
from pathlib import Path

import pandas as pd
from pyfaidx import Fasta


PRIMARY_CHROMS = {f"chr{chrom}" for chrom in range(1, 23)} | {
    "chrX",
    "chrY",
    "chrM",
}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def chromosome_key(chrom: str) -> tuple[int, int | str]:
    if chrom.startswith("chr"):
        suffix = chrom[3:]
        if suffix.isdigit() and 1 <= int(suffix) <= 22:
            return 0, int(suffix)
        if suffix == "X":
            return 0, 23
        if suffix == "Y":
            return 0, 24
    return 1, chrom


def extract_sequence(
    fasta: Fasta, chrom: str, start: int, end: int, strand: str
) -> str:
    sequence = str(fasta[chrom][start:end]).upper()
    return reverse_complement(sequence) if strand == "-" else sequence


def exact_coordinates(
    sequences: list[str],
    reference: Path,
    work_dir: Path,
    assembly: str,
) -> pd.DataFrame:
    """Return exact alignments emitted by minimap2, not exhaustive occurrence counts."""
    work_dir.mkdir(parents=True, exist_ok=True)
    query_path = work_dir / f"queries-{assembly}.fa"
    paf_path = work_dir / f"alignments-{assembly}.paf"
    query_tmp = query_path.with_suffix(query_path.suffix + ".tmp")
    with query_tmp.open("w") as output:
        for index, sequence in enumerate(sequences):
            output.write(f">{index}\n{sequence}\n")
    query_tmp.replace(query_path)
    threads = min(16, os.cpu_count() or 1)
    paf_tmp = paf_path.with_suffix(paf_path.suffix + ".tmp")
    with paf_tmp.open("w") as output:
        subprocess.run(
            [
                "minimap2",
                "-x",
                "sr",
                "-t",
                str(threads),
                "-N",
                "100",
                "--secondary=yes",
                "-p",
                "0",
                "-c",
                str(reference),
                str(query_path),
            ],
            check=True,
            stdout=output,
        )
    paf_tmp.replace(paf_path)

    exact = defaultdict(set)
    with paf_path.open() as alignments:
        for line in alignments:
            fields = line.rstrip().split("\t")
            query = int(fields[0])
            length = int(fields[1])
            if (
                int(fields[2]) == 0
                and int(fields[3]) == length
                and int(fields[9]) == length
                and int(fields[10]) == length
            ):
                exact[query].add(
                    (
                        fields[5],
                        int(fields[7]),
                        int(fields[8]),
                        fields[4],
                    )
                )

    rows = []
    for index, sequence in enumerate(sequences):
        candidates = sorted(
            exact[index],
            key=lambda row: (chromosome_key(row[0]), row[1], row[2], row[3]),
        )
        primary = [candidate for candidate in candidates if candidate[0] in PRIMARY_CHROMS]
        selected_pool = primary or candidates
        if not selected_pool:
            rows.append(
                {
                    "sequence": sequence,
                    "chrom": None,
                    "start": None,
                    "end": None,
                    "strand": None,
                    "coordinate_match_count": 0,
                    "primary_match_count": 0,
                    "nonprimary_match_count": 0,
                    "coordinates_unique": False,
                    "selected_coordinates_unique": False,
                    "contig_class": None,
                    "coordinate_resolution": "unmapped",
                }
            )
            continue
        chrom, start, end, strand = selected_pool[0]
        location = "primary" if primary else "nonprimary"
        uniqueness = "unique" if len(selected_pool) == 1 else "ambiguous_first"
        rows.append(
            {
                "sequence": sequence,
                "chrom": chrom,
                "start": start,
                "end": end,
                "strand": strand,
                "coordinate_match_count": len(candidates),
                "primary_match_count": len(primary),
                "nonprimary_match_count": len(candidates) - len(primary),
                "coordinates_unique": len(candidates) == 1,
                "selected_coordinates_unique": len(selected_pool) == 1,
                "contig_class": location,
                "coordinate_resolution": f"{uniqueness}_{location}_{assembly}",
            }
        )
    return pd.DataFrame(rows)


def liftover_coordinates(
    coordinates: pd.DataFrame,
    chain: Path,
    work_dir: Path,
    min_match: float = 0.95,
) -> pd.DataFrame:
    work_dir.mkdir(parents=True, exist_ok=True)
    source_bed = work_dir / "source-hg19.bed"
    lifted_bed = work_dir / "lifted-hg38.bed"
    unmapped_bed = work_dir / "unmapped-hg38.bed"
    with source_bed.open("w") as output:
        for index, row in coordinates.iterrows():
            output.write(
                f"{row.chrom}\t{int(row.start)}\t{int(row.end)}\t"
                f"{index}\t0\t{row.strand}\n"
            )
    lifted_tmp = lifted_bed.with_suffix(".bed.tmp")
    unmapped_tmp = unmapped_bed.with_suffix(".bed.tmp")
    subprocess.run(
        [
            "liftOver",
            "-multiple",
            f"-minMatch={min_match}",
            str(source_bed),
            str(chain),
            str(lifted_tmp),
            str(unmapped_tmp),
        ],
        check=True,
    )
    lifted_tmp.replace(lifted_bed)
    unmapped_tmp.replace(unmapped_bed)
    lifted = defaultdict(set)
    with lifted_bed.open() as mappings:
        for line in mappings:
            chrom, start, end, name, _, strand = line.rstrip().split("\t")[:6]
            lifted[int(name)].add((chrom, int(start), int(end), strand))

    rows = []
    for index, source in coordinates.iterrows():
        candidates = sorted(
            lifted[index],
            key=lambda row: (
                abs((row[2] - row[1]) - (int(source.end) - int(source.start))),
                chromosome_key(row[0]),
                row[1],
                row[2],
                row[3],
            ),
        )
        primary = [candidate for candidate in candidates if candidate[0] in PRIMARY_CHROMS]
        selected_pool = primary or candidates
        if not selected_pool:
            rows.append(
                {
                    "source_id": source.get("source_id", index),
                    "sequence": source.sequence,
                    "source_chrom": source.chrom,
                    "source_start": source.start,
                    "source_end": source.end,
                    "source_strand": source.strand,
                    "source_coordinate_match_count": source.coordinate_match_count,
                    "source_coordinates_unique": source.coordinates_unique,
                    "chrom": None,
                    "start": None,
                    "end": None,
                    "strand": None,
                    "liftover_match_count": 0,
                    "coordinates_unique": False,
                    "selected_coordinates_unique": False,
                    "coordinate_resolution": "unmapped_strict_hg19_to_hg38",
                }
            )
            continue
        chrom, start, end, strand = selected_pool[0]
        unique = source.coordinates_unique and len(candidates) == 1
        rows.append(
            {
                "source_id": source.get("source_id", index),
                "sequence": source.sequence,
                "source_chrom": source.chrom,
                "source_start": source.start,
                "source_end": source.end,
                "source_strand": source.strand,
                "source_coordinate_match_count": source.coordinate_match_count,
                "source_coordinates_unique": source.coordinates_unique,
                "chrom": chrom,
                "start": start,
                "end": end,
                "strand": strand,
                "liftover_match_count": len(candidates),
                "coordinates_unique": unique,
                "selected_coordinates_unique": len(selected_pool) == 1,
                "coordinate_resolution": (
                    "unique_strict_hg19_to_hg38"
                    if unique
                    else "ambiguous_first_strict_hg19_to_hg38"
                ),
            }
        )
    return pd.DataFrame(rows)


def liftover_centers(
    coordinates: pd.DataFrame,
    chain: Path,
    work_dir: Path,
    flank: int = 100,
) -> pd.DataFrame:
    source_windows = coordinates[
        ["source_id", "start", "end"]
    ].rename(
        columns={
            "start": "source_window_start",
            "end": "source_window_end",
        }
    )
    centers = coordinates.copy()
    centers["start"] = centers["start"].astype("int64") + flank - 1
    centers["end"] = centers["start"] + 2
    lifted = liftover_coordinates(
        centers,
        chain,
        work_dir,
        min_match=0.95,
    )
    lifted = lifted.rename(
        columns={
            "source_start": "source_center_start",
            "source_end": "source_center_end",
        }
    ).merge(
        source_windows,
        on="source_id",
        how="left",
        validate="one_to_one",
        sort=False,
    )
    mapped = lifted["chrom"].notna()
    target_centers = (
        lifted.loc[mapped, "start"].astype("int64")
        + lifted.loc[mapped, "end"].astype("int64")
    ) // 2
    lifted["liftover_start"] = lifted["start"].astype("Int64")
    lifted["liftover_end"] = lifted["end"].astype("Int64")
    lifted.loc[mapped, "start"] = target_centers - flank
    lifted.loc[mapped, "end"] = target_centers + flank
    lifted["start"] = lifted["start"].astype("Int64")
    lifted["end"] = lifted["end"].astype("Int64")
    lifted["liftover_start"] = lifted["liftover_start"].astype("Int64")
    lifted["liftover_end"] = lifted["liftover_end"].astype("Int64")
    lifted["coordinates_available"] = mapped
    return lifted
