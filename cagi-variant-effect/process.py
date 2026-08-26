#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import load_manifest, write_parquet
from scripts.coordinate_mapping import liftover_coordinates, reverse_complement


CONTRACT = load_manifest()["contracts"]["tasks"]["cagi-variant-effect"]
CONFIGS = CONTRACT["configs"]
DEFAULT_CONFIG = CONTRACT["default_config"]
NOTEBOOK_WINDOW = CONTRACT["notebook_window_length"]
EVALUATOR = CONTRACT["evaluator"]
ASSAY_CONSTRUCTS = CONTRACT["assay_constructs"]
SOURCE_FILES = (
    "challenge_IRF4.tsv",
    "challenge_TERT-HEK293T.tsv",
    "challenge_GP1BB.tsv",
    "challenge_HNF4A.tsv",
    "release_TERT-GBM.tsv",
    "challenge_HBG1.tsv",
    "challenge_IRF6.tsv",
    "release_PKLR.tsv",
    "challenge_LDLR.tsv",
    "release_ZFAND3.tsv",
    "challenge_MSMB.tsv",
    "challenge_SORT1.tsv",
    "release_F9.tsv",
    "release_MYCrs6983267.tsv",
    "challenge_ZFAND3.tsv",
    "release_HBB.tsv",
    "release_MSMB.tsv",
    "challenge_TERT-GBM.tsv",
    "release_SORT1.tsv",
    "release_TERT-HEK293T.tsv",
    "release_IRF4.tsv",
    "release_HNF4A.tsv",
    "challenge_F9.tsv",
    "challenge_HBB.tsv",
    "release_HBG1.tsv",
    "release_IRF6.tsv",
    "release_GP1BB.tsv",
    "challenge_PKLR.tsv",
    "release_LDLR.tsv",
    "challenge_MYCrs6983267.tsv",
)


def read_variants(input_dir: Path) -> pd.DataFrame:
    frames = []
    for filename in SOURCE_FILES:
        source_set, regulator = filename.removesuffix(".tsv").split("_", 1)
        frame = pd.read_csv(
            input_dir / filename,
            skiprows=7,
            sep="\t",
            header=None,
            names=["source_chrom", "source_pos", "source_ref", "source_alt",
                   "label", "confidence"],
        )
        frame["source_chrom"] = "chr" + frame["source_chrom"].astype(str)
        frame["source_strand"] = "+"
        frame["regulator"] = regulator
        frame["source_set"] = source_set
        frame["source_file"] = filename
        frame["source_row"] = np.arange(len(frame), dtype=np.int64)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def read_assay_insert(path: Path, expected_name: str) -> str:
    names = []
    sequences = []
    current = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if current:
                    sequences.append("".join(current))
                    current = []
                names.append(line[1:].strip())
            else:
                current.append(line.strip().upper())
    if current:
        sequences.append("".join(current))
    if names != [expected_name] or len(sequences) != 1:
        raise AssertionError(f"unexpected assay FASTA records in {path}")
    return sequences[0]


def replace_base(sequence: str, index: int, base: str) -> str:
    return sequence[:index] + base + sequence[index + 1 :]


def assay_construct_dataset(
    variants: pd.DataFrame,
    retained: pd.DataFrame,
    hg19: Fasta,
    raw_dir: Path,
) -> pd.DataFrame:
    complement = str.maketrans("ACGT", "TGCA")
    historical_indices = {
        (row.source_file, int(row.source_row)): int(row.source_index)
        for row in retained.itertuples(index=False)
    }
    frames = []
    for regulator, alignment in ASSAY_CONSTRUCTS["alignments"].items():
        template = read_assay_insert(
            raw_dir / alignment["fasta"],
            regulator,
        )
        query_start = alignment["query_start"]
        query_end = alignment["query_end"]
        source_start = alignment["source_start"]
        source_end = alignment["source_end"]
        source_chrom = alignment["source_chrom"]
        genomic_strand = alignment["genomic_strand"]
        aligned_query = template[query_start:query_end]
        if genomic_strand == "-":
            aligned_query = aligned_query.translate(complement)[::-1]
        genomic = str(hg19[source_chrom][source_start:source_end]).upper()
        mismatches = [
            index
            for index, (assay_base, genome_base) in enumerate(
                zip(aligned_query, genomic)
            )
            if assay_base != genome_base
        ]
        if (
            len(aligned_query) != source_end - source_start
            or mismatches != alignment["mismatch_offsets"]
        ):
            raise AssertionError(f"{regulator}: assay insert alignment differs")

        source_rows = variants[variants["regulator"].eq(regulator)].copy()
        records = []
        for source_index, row in source_rows.iterrows():
            genomic_index = int(row.source_pos) - 1 - source_start
            if genomic_strand == "+":
                variant_index = query_start + genomic_index
                assay_ref = row.source_ref
                assay_alt = row.source_alt
            else:
                variant_index = query_end - 1 - genomic_index
                assay_ref = row.source_ref.translate(complement)
                assay_alt = row.source_alt.translate(complement)
            if (
                not 0 <= variant_index < len(template)
                or assay_ref == assay_alt
            ):
                raise AssertionError(
                    f"{regulator}:{row.source_pos}: invalid assay allele mapping"
                )
            reference_sequence = replace_base(
                template,
                variant_index,
                assay_ref,
            )
            alternate_sequence = replace_base(
                template,
                variant_index,
                assay_alt,
            )
            if (
                reference_sequence[variant_index] != assay_ref
                or alternate_sequence[variant_index] != assay_alt
                or reference_sequence == alternate_sequence
            ):
                raise AssertionError(
                    f"{regulator}:{row.source_pos}: assay substitution is a no-op"
                )
            historical_source_index = historical_indices.get(
                (row.source_file, int(row.source_row))
            )
            genomic_ref = str(
                hg19[row.source_chrom][
                    int(row.source_pos) - 1 : int(row.source_pos)
                ]
            ).upper()
            records.append(
                {
                    "split": "test",
                    "sequence": reference_sequence,
                    "label": float(row.label),
                    "example_id": (
                        f"{row.source_chrom}:{row.source_pos}:"
                        f"{row.source_ref}:{row.source_alt}:"
                        f"{regulator}:{row.source_set}"
                    ),
                    "alt_sequence": alternate_sequence,
                    "source_index": np.int64(source_index),
                    "historical_source_index": historical_source_index,
                    "historical_benchmark_included": (
                        historical_source_index is not None
                    ),
                    "window_length": np.int16(len(template)),
                    "variant_index": np.int16(variant_index),
                    "regulator": regulator,
                    "source_set": row.source_set,
                    "cell_line": EVALUATOR["cell_line_by_regulator"][regulator],
                    "confidence": float(row.confidence),
                    "source_file": row.source_file,
                    "source_row": np.int64(row.source_row),
                    "source_chrom": row.source_chrom,
                    "source_pos": np.int64(row.source_pos),
                    "source_ref": row.source_ref,
                    "source_alt": row.source_alt,
                    "source_reference_matches_hg19": (
                        genomic_ref == row.source_ref
                    ),
                    "source_strand": row.source_strand,
                    "source_genome_build": "GRCh37/hg19",
                    "assay_orientation": (
                        "forward_genomic"
                        if genomic_strand == "+"
                        else "reverse_complement_genomic"
                    ),
                    "assay_template_ref": template[variant_index],
                    "assay_reference_matches_template": (
                        template[variant_index] == assay_ref
                    ),
                }
            )
        frames.append(pd.DataFrame(records))
    data = pd.concat(frames, ignore_index=True)
    data["historical_source_index"] = pd.array(
        data["historical_source_index"],
        dtype="Int64",
    )
    if len(data) != ASSAY_CONSTRUCTS["rows"]:
        raise AssertionError("CAGI assay construct row count differs")
    return data


def window_sequences(
    variants: pd.DataFrame,
    fasta: Fasta,
    length: int,
    chrom_column: str,
    pos_column: str,
    ref_column: str,
    alt_column: str,
) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    center = length // 2 - 1
    sequences, alt_sequences, starts, ends = [], [], [], []
    for row in variants.itertuples(index=False):
        chrom = getattr(row, chrom_column)
        pos = int(getattr(row, pos_column))
        ref = getattr(row, ref_column)
        alt = getattr(row, alt_column)
        start = pos - length // 2
        end = start + length
        sequence = str(fasta[chrom][start:end]).upper()
        if len(sequence) != length or sequence[center] != ref:
            raise AssertionError(
                f"reference mismatch at {chrom}:{pos} for {length}-nt window"
            )
        sequences.append(sequence)
        alt_sequences.append(sequence[:center] + alt + sequence[center + 1 :])
        starts.append(start)
        ends.append(end)
    return (
        sequences,
        alt_sequences,
        np.asarray(starts, dtype=np.int64),
        np.asarray(ends, dtype=np.int64),
    )


def dna_onehot(sequences: list[str]) -> np.ndarray:
    length = len(sequences[0])
    out = np.zeros((len(sequences), length, 4), dtype=np.float16)
    for row, sequence in enumerate(sequences):
        out[row, :, :] = 0.25
        encoded = np.frombuffer(sequence.encode(), dtype="S1")
        for base, column in zip("ACGT", range(4)):
            mask = encoded == base.encode()
            out[row, mask, :] = 0
            out[row, mask, column] = 1
    return out


def notebook_outputs(
    variants: pd.DataFrame,
    hg19: Fasta,
    output_dir: Path,
    expected_rows: int,
) -> pd.DataFrame:
    (output_dir / "combined_cagi.bed").unlink(missing_ok=True)
    center = NOTEBOOK_WINDOW // 2 - 1
    starts = variants["source_pos"].to_numpy(np.int64) - NOTEBOOK_WINDOW // 2
    retained_rows = []
    reference_sequences = []
    alternate_sequences = []
    fasta_path = output_dir / str(NOTEBOOK_WINDOW) / "cagi.fa"
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with fasta_path.open("w") as fasta_output:
        for index, row in variants.iterrows():
            start = int(starts[index])
            end = start + NOTEBOOK_WINDOW
            sequence = str(hg19[row.source_chrom][start:end]).upper()
            fasta_output.write(
                f">{row.source_chrom}:{start}-{end}(+)\n{sequence}\n"
            )
            if len(sequence) != NOTEBOOK_WINDOW or sequence[center] != row.source_ref:
                continue
            retained_rows.append(index)
            reference_sequences.append(sequence)
            alternate_sequences.append(
                sequence[:center] + row.source_alt + sequence[center + 1 :]
            )

    retained = variants.loc[retained_rows].reset_index(drop=True)
    retained["source_index"] = np.arange(len(retained), dtype=np.int64)
    retained["source_start_4096"] = (
        retained["source_pos"].to_numpy(np.int64) - NOTEBOOK_WINDOW // 2
    )
    retained["source_end_4096"] = (
        retained["source_start_4096"] + NOTEBOOK_WINDOW
    )
    retained["source_sequence_4096"] = reference_sequences
    retained["source_alt_sequence_4096"] = alternate_sequences
    if len(retained) != expected_rows:
        raise AssertionError(
            f"expected {expected_rows:,} retained variants, got {len(retained):,}"
        )

    bed_like = output_dir / "combined_cagi.bed_like.tsv"
    variants[
        [
            "source_chrom",
            "source_pos",
            "source_ref",
            "source_alt",
            "source_strand",
            "label",
            "confidence",
            "regulator",
            "source_set",
        ]
    ].to_csv(bed_like, sep="\t", header=False, index=False)
    bed = output_dir / str(NOTEBOOK_WINDOW) / "cagi.bed"
    retained.assign(
        bed_start=retained["source_start_4096"],
        bed_end=retained["source_end_4096"],
    )[
        [
            "source_chrom",
            "bed_start",
            "bed_end",
            "source_ref",
            "source_alt",
            "source_strand",
            "label",
            "confidence",
            "regulator",
            "source_set",
        ]
    ].to_csv(bed, sep="\t", header=False, index=False)
    retained.to_csv(
        output_dir / str(NOTEBOOK_WINDOW) / "final_cagi_metadata.csv"
    )

    h5_path = output_dir / str(NOTEBOOK_WINDOW) / "CAGI_onehot.h5"
    h5_tmp = h5_path.with_suffix(".h5.tmp")
    h5_tmp.unlink(missing_ok=True)
    with h5py.File(h5_tmp, "w") as output:
        ref = output.create_dataset(
            "ref",
            shape=(len(retained), NOTEBOOK_WINDOW, 4),
            dtype=np.float16,
        )
        alt = output.create_dataset(
            "alt",
            shape=(len(retained), NOTEBOOK_WINDOW, 4),
            dtype=np.float16,
        )
        for start in range(0, len(retained), 128):
            end = min(start + 128, len(retained))
            ref[start:end] = dna_onehot(reference_sequences[start:end])
            alt[start:end] = dna_onehot(alternate_sequences[start:end])
    h5_tmp.replace(h5_path)
    return retained


def add_hg38_metadata(
    retained: pd.DataFrame,
    hg38: Fasta,
    chain: Path,
    output_dir: Path,
) -> pd.DataFrame:
    source_coordinates = pd.DataFrame(
        {
            "source_id": retained["source_index"],
            "sequence": retained["source_sequence_4096"],
            "chrom": retained["source_chrom"],
            "start": retained["source_pos"].to_numpy(np.int64) - 1,
            "end": retained["source_pos"].to_numpy(np.int64),
            "strand": "+",
            "coordinate_match_count": 1,
            "coordinates_unique": True,
        }
    )
    lifted = liftover_coordinates(
        source_coordinates,
        chain,
        output_dir / "liftover",
    ).sort_values("source_id")
    if lifted["chrom"].isna().any() or not lifted["coordinates_unique"].all():
        raise AssertionError("CAGI variants do not lift uniquely to hg38")

    normalized_ref, normalized_alt, transformations = [], [], []
    for index, row in lifted.iterrows():
        ref = retained.loc[index, "source_ref"]
        alt = retained.loc[index, "source_alt"]
        if row.strand == "-":
            ref = reverse_complement(ref)
            alt = reverse_complement(alt)
            transformation = "reverse_complemented"
        else:
            transformation = "unchanged"
        observed_ref = str(hg38[row.chrom][int(row.start) : int(row.end)]).upper()
        if observed_ref != ref:
            raise AssertionError(
                f"hg38 reference mismatch at {row.chrom}:{int(row.start) + 1}"
            )
        normalized_ref.append(ref)
        normalized_alt.append(alt)
        transformations.append(transformation)

    retained = retained.copy()
    retained["chrom"] = lifted["chrom"].to_numpy()
    retained["pos"] = lifted["start"].to_numpy(np.int64) + 1
    retained["ref"] = normalized_ref
    retained["alt"] = normalized_alt
    retained["strand"] = "+"
    retained["genome_build"] = "GRCh38/hg38"
    retained["liftover_unique"] = True
    retained["liftover_strand"] = lifted["strand"].to_numpy()
    retained["allele_transformation"] = transformations
    lifted.to_parquet(
        output_dir / "liftover" / "coordinates_hg38.parquet",
        index=False,
        compression="zstd",
    )
    return retained


def dataset_for_window(
    retained: pd.DataFrame,
    hg19: Fasta,
    hg38: Fasta,
    length: int,
) -> pd.DataFrame:
    source_sequence, source_alt_sequence, source_start, source_end = (
        window_sequences(
            retained,
            hg19,
            length,
            "source_chrom",
            "source_pos",
            "source_ref",
            "source_alt",
        )
    )
    hg38_sequence, hg38_alt_sequence, start, end = window_sequences(
        retained,
        hg38,
        length,
        "chrom",
        "pos",
        "ref",
        "alt",
    )
    regulator = retained["regulator"].astype(str).to_numpy()
    evaluation_included = np.isin(
        regulator,
        EVALUATOR["included_regulators"],
    )
    cell_line = pd.array([pd.NA] * len(retained), dtype="string")
    for regulator_name, value in EVALUATOR["cell_line_by_regulator"].items():
        cell_line[regulator == regulator_name] = value
    example_id = [
        f"{chrom}:{pos}:{ref}:{alt}:{regulator}:{source_set}"
        for chrom, pos, ref, alt, regulator, source_set in zip(
            retained["source_chrom"],
            retained["source_pos"],
            retained["source_ref"],
            retained["source_alt"],
            regulator,
            retained["source_set"],
        )
    ]
    return pd.DataFrame(
        {
            "split": "test",
            "sequence": source_sequence,
            "label": retained["label"].to_numpy(float),
            "example_id": example_id,
            "alt_sequence": source_alt_sequence,
            "source_index": retained["source_index"].to_numpy(np.int64),
            "window_length": np.full(len(retained), length, dtype=np.int16),
            "variant_index": np.full(
                len(retained), length // 2 - 1, dtype=np.int16
            ),
            "regulator": regulator,
            "source_set": retained["source_set"].astype(str).to_numpy(),
            "cell_line": cell_line,
            "evaluation_included": evaluation_included,
            "confidence": retained["confidence"].to_numpy(float),
            "source_chrom": retained["source_chrom"].astype(str).to_numpy(),
            "source_start": source_start,
            "source_end": source_end,
            "source_pos": retained["source_pos"].to_numpy(np.int64),
            "source_ref": retained["source_ref"].astype(str).to_numpy(),
            "source_alt": retained["source_alt"].astype(str).to_numpy(),
            "source_strand": retained["source_strand"].astype(str).to_numpy(),
            "source_genome_build": "GRCh37/hg19",
            "chrom": retained["chrom"].astype(str).to_numpy(),
            "start": start,
            "end": end,
            "pos": retained["pos"].to_numpy(np.int64),
            "ref": retained["ref"].astype(str).to_numpy(),
            "alt": retained["alt"].astype(str).to_numpy(),
            "strand": retained["strand"].astype(str).to_numpy(),
            "genome_build": "GRCh38/hg38",
            "liftover_unique": retained["liftover_unique"].to_numpy(),
            "liftover_strand": retained["liftover_strand"].astype(str).to_numpy(),
            "allele_transformation": retained[
                "allele_transformation"
            ].astype(str).to_numpy(),
            "hg38_sequence": hg38_sequence,
            "hg38_alt_sequence": hg38_alt_sequence,
            "sequence_matches_hg38": np.asarray(source_sequence)
            == np.asarray(hg38_sequence),
        }
    )


def main() -> None:
    task_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input-dir", type=Path, default=task_root / "input_data" / "raw"
    )
    parser.add_argument(
        "--hg19",
        type=Path,
        default=task_root.parent / "reference_data" / "hg19.fa",
    )
    parser.add_argument(
        "--hg38",
        type=Path,
        default=task_root.parent / "reference_data" / "hg38.fa",
    )
    parser.add_argument(
        "--chain",
        type=Path,
        default=task_root.parent
        / "reference_data"
        / "hg19ToHg38.over.chain",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=task_root / "processed_data"
    )
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    variants = read_variants(args.input_dir)
    hg19 = Fasta(str(args.hg19), as_raw=True, sequence_always_upper=True)
    hg38 = Fasta(str(args.hg38), as_raw=True, sequence_always_upper=True)
    base_configs = {
        name: config
        for name, config in CONFIGS.items()
        if "source_config" not in config and name != "assay-constructs"
    }
    expected_row_counts = {config["rows"] for config in base_configs.values()}
    if len(expected_row_counts) != 1:
        raise AssertionError("CAGI base configs must share one retained-row count")
    retained = notebook_outputs(
        variants,
        hg19,
        args.output_dir,
        expected_row_counts.pop(),
    )
    retained = add_hg38_metadata(
        retained, hg38, args.chain, args.output_dir
    )
    assay_data = assay_construct_dataset(
        variants,
        retained,
        hg19,
        task_root / "raw_data",
    )
    write_parquet(
        assay_data,
        task_root / CONFIGS["assay-constructs"]["path"],
    )

    datasets = {}
    for config_name, config in base_configs.items():
        length = config["window_length"]
        data = dataset_for_window(retained, hg19, hg38, length)
        if len(data) != config["rows"]:
            raise AssertionError(f"{config_name}: row count differs from contract")
        write_parquet(
            data,
            task_root / config["path"],
        )
        datasets[config_name] = data

    for config_name, config in CONFIGS.items():
        if "source_config" not in config:
            continue
        data = datasets[config["source_config"]]
        row_filter = config["row_filter"]
        data = data[
            data[row_filter["column"]].eq(row_filter["equals"])
        ].reset_index(drop=True)
        if len(data) != config["rows"]:
            raise AssertionError(f"{config_name}: row count differs from contract")
        output = args.parquet if config_name == DEFAULT_CONFIG else task_root / config["path"]
        write_parquet(data, output)
        datasets[config_name] = data

    default_data = datasets[DEFAULT_CONFIG]
    print(
        f"wrote {len(default_data):,} official rows and "
        f"{len(retained):,} rows for each model-specific window, plus "
        f"{len(assay_data):,} assay-construct rows"
    )


if __name__ == "__main__":
    main()
