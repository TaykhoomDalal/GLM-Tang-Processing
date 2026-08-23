from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


BASES = np.array([b"A", b"C", b"G", b"T"], dtype="S1")


def load_manifest() -> dict:
    return json.loads(
        (Path(__file__).resolve().parents[1] / "manifest.json").read_text()
    )


def edit_distance(left: str, right: str) -> int:
    if left == right:
        return 0
    if len(left) > len(right):
        left, right = right, left
    previous = list(range(len(left) + 1))
    for row, right_base in enumerate(right, 1):
        current = [row]
        for column, left_base in enumerate(left, 1):
            current.append(
                min(
                    current[-1] + 1,
                    previous[column] + 1,
                    previous[column - 1] + (left_base != right_base),
                )
            )
        previous = current
    return previous[-1]


def onehot_to_sequences(onehot: np.ndarray) -> np.ndarray:
    if onehot.ndim != 3 or onehot.shape[-1] != 4:
        raise ValueError(f"expected (rows, length, 4), got {onehot.shape}")
    indices = onehot.argmax(axis=-1)
    chars = BASES[indices]
    chars[onehot.sum(axis=-1) == 0] = b"N"
    length = onehot.shape[1]
    return chars.copy().view(f"S{length}").reshape(-1).astype(str)


def copy_exact(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    shutil.copy2(source, temporary)
    temporary.replace(target)
    if sha256(source) != sha256(target):
        raise RuntimeError(f"copy mismatch: {source} != {target}")


def write_parquet(data: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.unlink(missing_ok=True)
    data.to_parquet(temporary, index=False, compression="zstd")
    temporary.replace(path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def assert_h5_equal(expected: Path, actual: Path, rows_per_chunk: int = 1024) -> None:
    with h5py.File(expected) as left, h5py.File(actual) as right:
        if set(left.keys()) != set(right.keys()):
            raise AssertionError(f"HDF5 keys differ: {expected} != {actual}")
        if dict(left.attrs) != dict(right.attrs):
            raise AssertionError(f"HDF5 attributes differ: {expected} != {actual}")
        for key in left:
            a, b = left[key], right[key]
            if not isinstance(a, h5py.Dataset) or not isinstance(b, h5py.Dataset):
                raise TypeError(f"nested HDF5 groups are unsupported: {key}")
            if a.shape != b.shape or a.dtype != b.dtype or dict(a.attrs) != dict(b.attrs):
                raise AssertionError(f"HDF5 dataset metadata differs: {key}")
            if not a.shape:
                if a[()] != b[()]:
                    raise AssertionError(f"HDF5 scalar differs: {key}")
                continue
            for start in range(0, a.shape[0], rows_per_chunk):
                stop = min(start + rows_per_chunk, a.shape[0])
                left_rows, right_rows = a[start:stop], b[start:stop]
                equal = (
                    np.array_equal(left_rows, right_rows, equal_nan=True)
                    if np.issubdtype(a.dtype, np.number)
                    else np.array_equal(left_rows, right_rows)
                )
                if not equal:
                    raise AssertionError(f"HDF5 values differ: {key}[{start}:{stop}]")
