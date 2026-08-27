from __future__ import annotations

import hashlib
import shutil
import threading
import unittest
import uuid
from pathlib import Path
from unittest import mock

from scripts import build_hf_release


class HuggingFaceReleaseTests(unittest.TestCase):
    def setUp(self) -> None:
        self.root = build_hf_release.ROOT
        self.scratch = (
            self.root.parent
            / f".{self.root.name}-hf-test-{uuid.uuid4().hex}"
        )
        self.scratch.mkdir()

    def tearDown(self) -> None:
        if self.scratch.is_symlink():
            self.scratch.unlink()
        elif self.scratch.exists():
            shutil.rmtree(self.scratch)

    @staticmethod
    def record(data: bytes) -> dict:
        return {
            "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
        }

    def test_verified_snapshot_and_staged_copy_match_manifest(self) -> None:
        data = b"verified source bytes"
        source = self.scratch / "source.parquet"
        snapshot = self.scratch / "snapshot.parquet"
        staged = self.scratch / "staged.parquet"
        source.write_bytes(data)
        record = self.record(data)

        build_hf_release.copy_verified_source(
            source,
            snapshot,
            record,
            "task/data.parquet",
        )
        source.write_bytes(b"regenerated after snapshot")
        build_hf_release.copy_verified_source(
            snapshot,
            staged,
            record,
            "task/data.parquet",
        )

        self.assertEqual(snapshot.read_bytes(), data)
        self.assertEqual(staged.read_bytes(), data)

    def test_concurrent_regeneration_during_copy_is_rejected(self) -> None:
        data = b"A" * 4096
        source = self.scratch / "source.parquet"
        snapshot = self.scratch / "snapshot.parquet"
        source.write_bytes(data)
        record = self.record(data)
        regenerate = threading.Event()
        regenerated = threading.Event()
        real_hash = build_hf_release.hash_regular_file

        def regenerate_source() -> None:
            self.assertTrue(regenerate.wait(timeout=5))
            source.write_bytes(b"B" * len(data))
            regenerated.set()

        def synchronized_hash(path: Path) -> tuple[int, str]:
            if path == source:
                regenerate.set()
                self.assertTrue(regenerated.wait(timeout=5))
            return real_hash(path)

        worker = threading.Thread(target=regenerate_source)
        worker.start()
        try:
            with mock.patch.object(
                build_hf_release,
                "hash_regular_file",
                side_effect=synchronized_hash,
            ):
                with self.assertRaisesRegex(
                    AssertionError,
                    "source differs from manifest",
                ):
                    build_hf_release.copy_verified_source(
                        source,
                        snapshot,
                        record,
                        "task/data.parquet",
                    )
        finally:
            worker.join(timeout=5)
        self.assertFalse(worker.is_alive())
        self.assertFalse(snapshot.exists())

    def test_hash_mismatch_removes_partial_snapshot(self) -> None:
        source = self.scratch / "source.parquet"
        snapshot = self.scratch / "snapshot.parquet"
        source.write_bytes(b"unexpected")

        with self.assertRaisesRegex(
            AssertionError,
            "copied source differs from manifest",
        ):
            build_hf_release.copy_verified_source(
                source,
                snapshot,
                self.record(b"expected"),
                "task/data.parquet",
            )

        self.assertFalse(snapshot.exists())

    def test_rejects_repository_output_paths(self) -> None:
        with self.assertRaises(ValueError):
            build_hf_release.resolve_output(self.root / "hf-release")
        with self.assertRaises(ValueError):
            build_hf_release.resolve_output(self.root.parent)

    def test_rejects_symlinked_output(self) -> None:
        target = self.scratch / "target"
        target.mkdir()
        output = self.scratch / "output"
        output.symlink_to(target, target_is_directory=True)
        with self.assertRaises(ValueError):
            build_hf_release.resolve_output(output)

    def test_rejects_symlinked_parent_resolving_into_repository(self) -> None:
        linked_parent = self.scratch / "repository"
        linked_parent.symlink_to(self.root, target_is_directory=True)
        with self.assertRaises(ValueError):
            build_hf_release.resolve_output(linked_parent / "hf-release")

    def test_atomic_publication_never_replaces_concurrent_target(self) -> None:
        staging = self.scratch / "staging"
        output = self.scratch / "output"
        staging.mkdir()
        output.mkdir()
        (staging / "candidate").write_text("candidate")
        (output / "winner").write_text("winner")

        with self.assertRaises(FileExistsError):
            build_hf_release.atomic_rename_noreplace(staging, output)

        self.assertEqual((output / "winner").read_text(), "winner")
        self.assertTrue((staging / "candidate").is_file())

    def test_expected_files_supports_archive_and_corrected_configs(self) -> None:
        manifest = {
            "contracts": {
                "tasks": {
                    "example": {
                        "release_configs": {
                            "archive": {"path": "data.parquet"},
                            "corrected": {"path": "data-evaluation.parquet"},
                        }
                    }
                }
            }
        }
        self.assertEqual(
            build_hf_release.expected_files("example", manifest, {}),
            {
                "README.md",
                "archive/train.parquet",
                "archive/validation.parquet",
                "archive/test.parquet",
                "corrected/train.parquet",
                "corrected/validation.parquet",
                "corrected/test.parquet",
            },
        )

    def test_card_policy_accepts_only_stable_main_links(self) -> None:
        task = "example"
        card = "\n".join([
            build_hf_release.PROCESSING_TREE_URL,
            f"{build_hf_release.PROCESSING_REPOSITORY}/blob/main/{task}/README.md",
            build_hf_release.PROCESSING_MANIFEST_URL,
        ]).encode()
        build_hf_release.validate_card(card, task, "HEAD:card")

        revision_card = card + (
            b"\n"
            + build_hf_release.PROCESSING_REPOSITORY.encode()
            + b"/blob/0123456789abcdef0123456789abcdef01234567/file"
        )
        with self.assertRaises(AssertionError):
            build_hf_release.validate_card(
                revision_card,
                task,
                "HEAD:card",
            )


if __name__ == "__main__":
    unittest.main()
