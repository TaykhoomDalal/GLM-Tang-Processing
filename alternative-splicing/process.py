#!/usr/bin/env python3
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.common import load_manifest

CONTRACT = load_manifest()["contracts"]["tasks"]["alternative-splicing"]
TISSUES = CONTRACT["tissue_order"]
TARGET_TRANSFORM = CONTRACT["target_transform"]
VALIDATION_FILTER = CONTRACT["validation_filter"]
EVALUATOR = CONTRACT["evaluator"]
if TARGET_TRANSFORM["kind"] != "psi_logit_deviation_from_mean_logit":
    raise ValueError("unsupported alternative-splicing target transform")
BASE_TO_INDEX = {base: index for index, base in enumerate("ACGT")}


def logit(values: np.ndarray) -> np.ndarray:
    epsilon = TARGET_TRANSFORM["clip_epsilon"]
    clipped = np.clip(values, epsilon, 1 - epsilon)
    return np.log(clipped) - np.log(1 - clipped)


def encode(sequence: str) -> np.ndarray:
    onehot = np.zeros((len(sequence), 4))
    for index, base in enumerate(sequence):
        column = BASE_TO_INDEX.get(base)
        if column is not None:
            onehot[index, column] = 1
    return onehot


def source_splits(raw_path: Path) -> dict[str, pd.DataFrame]:
    raw = pd.read_csv(raw_path)
    cassette = raw[raw["cassette_exon"].eq("Yes")].copy()
    exon = cassette["exon_location"].str.extract(
        r"^(?P<chrom>chr[^:]+):(?P<exon_start>\d+)-(?P<exon_end>\d+)$"
    )
    intron = cassette["exon_boundary"].str.extract(
        r"^chr[^:]+:(?P<intron_start>\d+)-(?P<intron_end>\d+)$"
    )
    if exon.isna().any().any() or intron.isna().any().any():
        raise AssertionError("unparseable ASCOT coordinates")
    for column in ("exon_start", "exon_end"):
        exon[column] = exon[column].astype(np.int64)
    for column in ("intron_start", "intron_end"):
        intron[column] = intron[column].astype(np.int64)
    cassette = pd.concat(
        [exon.reset_index(drop=True), intron.reset_index(drop=True), cassette.reset_index()],
        axis=1,
    )
    cassette = cassette.drop(columns="index").rename(
        columns={"exon_strand": "strand"}
    )
    cassette["exon_length"] = pd.to_numeric(cassette["exon_length"])
    train_chroms = ["chr4", "chr6", "chr8"] + [
        f"chr{chrom}" for chrom in range(10, 23)
    ] + ["chrX", "chrY"]
    splits = {
        "train": cassette[cassette["chrom"].isin(train_chroms)].reset_index(drop=True),
        "test": cassette[
            cassette["chrom"].isin(["chr2", "chr3", "chr5"])
        ].reset_index(drop=True),
        "valid": cassette[
            cassette["chrom"].isin(["chr1", "chr7", "chr9"])
        ].reset_index(drop=True),
    }
    valid_psi = (
        splits["valid"][TISSUES]
        .replace(TARGET_TRANSFORM["missing_value"], np.nan)
        .to_numpy(float)
        / TARGET_TRANSFORM["percentage_scale"]
    )
    # Tang's distributed validation file keeps only tissue-variable exons.
    splits["valid"] = splits["valid"][
        np.nanstd(valid_psi, axis=1)
        > VALIDATION_FILTER["minimum_psi_standard_deviation"]
    ]
    return splits


def verify_or_rebuild_inputs(
    raw_path: Path, input_dir: Path, rebuild: bool
) -> None:
    expected = source_splits(raw_path)
    input_dir.mkdir(parents=True, exist_ok=True)
    for split, frame in expected.items():
        path = input_dir / f"gtex_{split}_psi.csv"
        if rebuild:
            frame.to_csv(path)
        actual = pd.read_csv(path, index_col=0)
        pd.testing.assert_frame_equal(
            actual,
            frame,
            check_dtype=False,
            check_exact=False,
            rtol=1e-12,
            atol=1e-12,
        )


def main() -> None:
    task_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=task_root / "input_data")
    parser.add_argument(
        "--raw",
        type=Path,
        default=task_root / "raw_data" / "gtex_psi.csv.gz",
    )
    parser.add_argument("--rebuild-inputs", action="store_true")
    parser.add_argument(
        "--genome",
        type=Path,
        default=task_root.parent / "reference_data" / "hg38.fa",
    )
    parser.add_argument("--output-dir", type=Path, default=task_root / "processed_data")
    parser.add_argument("--parquet", type=Path, default=task_root / "data.parquet")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    verify_or_rebuild_inputs(args.raw, args.input_dir, args.rebuild_inputs)
    fasta = Fasta(str(args.genome), as_raw=False)
    parquet_frames = []
    seq_path = args.output_dir / "seq.h5"
    delta_path = args.output_dir / "delta_logit.h5"
    seq_tmp = seq_path.with_suffix(".h5.tmp")
    delta_tmp = delta_path.with_suffix(".h5.tmp")
    seq_tmp.unlink(missing_ok=True)
    delta_tmp.unlink(missing_ok=True)
    with (
        h5py.File(seq_tmp, "w") as seq_h5,
        h5py.File(delta_tmp, "w") as delta_h5,
    ):
        for source_split, split in (("test", "test"), ("valid", "val"), ("train", "train")):
            source = pd.read_csv(
                args.input_dir / f"gtex_{source_split}_psi.csv", index_col=0
            )
            psi = source[TISSUES].to_numpy(float)
            psi[psi == TARGET_TRANSFORM["missing_value"]] = np.nan
            mean = np.nanmean(psi, axis=1)[:, None]
            if np.mean(mean) > 1:
                psi /= TARGET_TRANSFORM["percentage_scale"]
                mean /= TARGET_TRANSFORM["percentage_scale"]
            target = logit(psi)
            evaluator_mean_logit = np.nanmean(target, axis=1)[:, None]
            evaluator_delta = target - evaluator_mean_logit
            tang_mean_logit = logit(mean)
            tang_delta = target - tang_mean_logit
            target_with_mean = np.stack(
                [
                    tang_delta,
                    np.repeat(tang_mean_logit, len(TISSUES), axis=1),
                ],
                axis=-1,
            )

            count = len(source)
            x_seq = seq_h5.create_dataset(
                f"x_{source_split}", shape=(count, 800, 4), dtype=np.float64
            )
            x_delta = delta_h5.create_dataset(
                f"x_{source_split}", shape=(count, 800, 4), dtype=np.float64
            )
            seq_h5.create_dataset(f"y_{source_split}", data=target)
            seq_h5.create_dataset(
                f"m_{source_split}",
                data=np.repeat(tang_mean_logit, len(TISSUES), axis=1),
            )
            delta_h5.create_dataset(f"y_{source_split}", data=target_with_mean)

            sequences = []
            acceptor_sequences = []
            donor_sequences = []
            for output_index, row in enumerate(source.itertuples()):
                sequence = fasta.get_seq(
                    row.chrom,
                    row.exon_start - 300,
                    row.exon_end + 300,
                    row.strand == "-",
                ).seq.upper()
                acceptor = sequence[:400]
                donor = sequence[-400:]
                combined = acceptor + donor
                onehot = encode(combined)
                x_seq[output_index] = onehot
                x_delta[output_index] = onehot
                sequences.append(combined)
                acceptor_sequences.append(acceptor)
                donor_sequences.append(donor)

            observed = np.sum(np.isfinite(target), axis=1)
            maximum_delta_psi = np.nanmax(np.abs(psi - mean), axis=1)
            plus = source["strand"].eq("+").to_numpy()
            exon_start = source["exon_start"].to_numpy(np.int64)
            exon_end = source["exon_end"].to_numpy(np.int64)
            acceptor_chrom_start = np.where(
                plus, exon_start - 301, exon_end - 100
            )
            acceptor_chrom_end = np.where(
                plus, exon_start + 99, exon_end + 300
            )
            donor_chrom_start = np.where(
                plus, exon_end - 100, exon_start - 301
            )
            donor_chrom_end = np.where(
                plus, exon_end + 300, exon_start + 99
            )
            left_end = np.where(
                acceptor_chrom_start < donor_chrom_start,
                acceptor_chrom_end,
                donor_chrom_end,
            )
            right_start = np.maximum(
                acceptor_chrom_start,
                donor_chrom_start,
            )
            arm_distance = right_start - left_end
            arm_relationship = np.where(
                arm_distance < 0,
                "overlapping",
                np.where(arm_distance > 0, "gapped", "contiguous"),
            )
            parquet_frames.append(
                pd.DataFrame(
                    {
                        "split": split,
                        "sequence": sequences,
                        "acceptor_sequence": acceptor_sequences,
                        "donor_sequence": donor_sequences,
                        "sequence_layout": "acceptor_400+donor_400",
                        "arm_relationship": arm_relationship,
                        "arm_overlap_or_gap_length": np.abs(
                            arm_distance
                        ).astype(np.int32),
                        "label": [
                            row.tolist() for row in evaluator_delta
                        ],
                        "label_mask": [
                            row.tolist()
                            for row in np.isfinite(evaluator_delta)
                        ],
                        "aux_target_tang_delta_logit": [
                            row.tolist() for row in tang_delta
                        ],
                        "example_id": source["exon_id"].astype(str).to_numpy(),
                        "source_index": source.index.to_numpy(np.int64),
                        "chrom": source["chrom"].astype(str).to_numpy(),
                        "start": source["exon_start"].to_numpy(np.int64) - 1,
                        "end": source["exon_end"].to_numpy(np.int64),
                        "strand": source["strand"].astype(str).to_numpy(),
                        "intron_start": source["intron_start"].to_numpy(np.int64) - 1,
                        "intron_end": source["intron_end"].to_numpy(np.int64),
                        "exon_id": source["exon_id"].astype(str).to_numpy(),
                        "gene_id": source["gene_id"].astype(str).to_numpy(),
                        "gene_symbol": source["gene_symbol"].astype(str).to_numpy(),
                        "gene_type": source["gene_type"].astype(str).to_numpy(),
                        "genome_build": "GRCh38/hg38",
                        "sequence_matches_hg38": True,
                        "coordinates_source_provided": True,
                        "target_mean_logit": evaluator_mean_logit[:, 0],
                        "target_observed_tissue_count": observed.astype(np.int16),
                        "evaluation_included": (
                            observed >= EVALUATOR["minimum_observed_tissues"]
                        )
                        & (
                            maximum_delta_psi
                            >= EVALUATOR[
                                "minimum_max_absolute_psi_deviation"
                            ]
                        ),
                        "acceptor_window_start": np.zeros(count, dtype=np.int16),
                        "acceptor_window_end": np.full(count, 400, dtype=np.int16),
                        "acceptor_chrom_start": acceptor_chrom_start,
                        "acceptor_chrom_end": acceptor_chrom_end,
                        "acceptor_junction_in_sequence": np.full(
                            count, 300, dtype=np.int16
                        ),
                        "donor_window_start": np.full(count, 400, dtype=np.int16),
                        "donor_window_end": np.full(count, 800, dtype=np.int16),
                        "donor_chrom_start": donor_chrom_start,
                        "donor_chrom_end": donor_chrom_end,
                        "donor_junction_in_sequence": np.full(
                            count, 500, dtype=np.int16
                        ),
                    }
                )
            )

            if not np.array_equal(x_seq[:], x_delta[:]):
                raise AssertionError(f"{split} sequence outputs differ")
            if not np.array_equal(
                delta_h5[f"y_{source_split}"][:, :, 0],
                seq_h5[f"y_{source_split}"][:] - seq_h5[f"m_{source_split}"][:],
                equal_nan=True,
            ):
                raise AssertionError(f"{split} delta-logit mismatch")

    seq_tmp.replace(seq_path)
    delta_tmp.replace(delta_path)
    data = pd.concat(parquet_frames, ignore_index=True)
    arrays = []
    for column in data.columns:
        if column in {"label", "aux_target_tang_delta_logit"}:
            values = np.stack(data[column].to_numpy()).astype(np.float64)
            arrays.append(
                pa.FixedSizeListArray.from_arrays(
                    pa.array(values.reshape(-1), type=pa.float64()),
                    len(TISSUES),
                )
            )
        elif column == "label_mask":
            values = np.stack(data[column].to_numpy()).astype(bool)
            arrays.append(
                pa.FixedSizeListArray.from_arrays(
                    pa.array(values.reshape(-1), type=pa.bool_()),
                    len(TISSUES),
                )
            )
        else:
            arrays.append(pa.array(data[column]))
    table = pa.Table.from_arrays(arrays, names=list(data.columns))
    temporary = args.parquet.with_suffix(args.parquet.suffix + ".tmp")
    pq.write_table(table, temporary, compression="zstd")
    temporary.replace(args.parquet)
    if len(pd.read_parquet(args.parquet)) != len(data):
        raise AssertionError("parquet row count mismatch")
    print(f"wrote {len(data):,} rows to {args.parquet}")


if __name__ == "__main__":
    main()
