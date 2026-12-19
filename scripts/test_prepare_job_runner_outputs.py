#!/usr/bin/env python3
"""Focused tests for the Job Runner raw-output ZIP preparation utility.

Every archive is an inert fixture written to a temporary directory.
"""

from __future__ import annotations

import ast
import hashlib
import io
import json
import os
import stat
import sys
import tempfile
import unittest
import warnings
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest import mock

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_job_runner_outputs as prepare  # noqa: E402

SOURCE = "0123456789abcdef0123456789abcdef01234567"
ARTIFACT = "861596"
MANIFEST = f"run_manifest_{ARTIFACT}.json"
NOT_A_MANIFEST = "is not an amr.v3-run-manifest.v1 run manifest"

# Job Runner's own run_manifest.json and amr_progress.json are not contracts of
# this repository, so these are stand-ins. The stand-in manifest contradicts
# the run: reading it in place of run_manifest_<id>.json would fail.
JOB_RUNNER_MANIFEST = json.dumps(
    {
        "outputs": {"full": {"name": "other.csv", "bytes": 1, "sha256": "0" * 64}},
        "schema": "amr.v3-run-manifest.v1",
        "source_commit": "f" * 40,
    }
).encode()
JOB_RUNNER_PROGRESS = b'{"phase": "analysis", "percent": 100}\n'


def _identity(data: bytes) -> dict:
    return {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def native_run(artifact: str = ARTIFACT, *, regional: bool = True) -> tuple[dict, dict]:
    """Return inert run files and a run manifest shaped like the v3 writer's."""
    summary = f"simulation_summary_{artifact}.csv"
    config = f"amr-v3-effective-config_{artifact}.json"
    files = {
        summary: b"time_step,value\n0,1\n1,2\n",
        config: b'{"schema": "amr.v3-run-config.v1"}\n',
    }
    full = {"name": summary, "rows": 2, "columns": 2, **_identity(files[summary])}
    outputs = {"full": full, "regional_resistance": None, "scoped_deaths": None}
    if regional:
        name = f"regional_resistance_{artifact}.csv"
        files[name] = b"time_step,value\n0,3\n"
        outputs["regional_resistance"] = {
            "name": name,
            "rows": 1,
            "columns": 2,
            **_identity(files[name]),
        }
    run_id, _, repeat_id = artifact.partition("_repeat_")
    manifest = {
        "binary_sha256": "b" * 64,
        "effective_config": {"file": _identity(files[config]), "name": config},
        "identity": {
            "artifact_id": artifact,
            "repeat_id": int(repeat_id or 0),
            "run_id": int(run_id),
        },
        "outcome": {"completed_passes": 2},
        "outputs": outputs,
        "schema": "amr.v3-run-manifest.v1",
        "source_commit": SOURCE,
        "trajectory": "natural-day-zero",
    }
    return files, manifest


def raw_members(files: dict, manifest: dict, artifact: str = ARTIFACT) -> dict:
    """Lay the run out like the flat members of a Job Runner raw ZIP."""
    return {
        **files,
        "run_manifest.json": JOB_RUNNER_MANIFEST,
        f"run_manifest_{artifact}.json": (
            json.dumps(manifest, indent=2, sort_keys=True) + "\n"
        ).encode(),
        "amr_progress.json": JOB_RUNNER_PROGRESS,
    }


def write_zip(path: Path, members, compression: int = zipfile.ZIP_DEFLATED) -> None:
    """Write (name or ZipInfo, bytes) pairs. A dict supplies its items."""
    pairs = members.items() if isinstance(members, dict) else members
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # duplicate-name fixtures
        with zipfile.ZipFile(path, "w", compression) as archive:
            for name, data in pairs:
                archive.writestr(name, data)


class PrepareJobRunnerOutputsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary_directory.cleanup)
        self.root = Path(self.temporary_directory.name).resolve()
        self.raw_zip = self.root / "raw-outputs.zip"
        self.output = self.root / "prepared"

    def run_cli(self, source: str = SOURCE) -> tuple[int, str, str]:
        stdout, stderr = io.StringIO(), io.StringIO()
        argv = [
            "prepare_job_runner_outputs.py",
            str(self.raw_zip),
            str(self.output),
            "--source-commit",
            source,
        ]
        with redirect_stdout(stdout), redirect_stderr(stderr):
            status = prepare.main(argv)
        return status, stdout.getvalue(), stderr.getvalue()

    def snapshot(self) -> dict[str, bytes | None]:
        """Return every path under the temporary root with each file's bytes."""
        return {
            path.relative_to(self.root).as_posix(): (
                path.read_bytes() if path.is_file() else None
            )
            for path in sorted(self.root.rglob("*"))
        }

    def assert_prepared(self, members: dict, artifact: str = ARTIFACT) -> str:
        """The run is extracted intact, its summary printed, the ZIP unchanged."""
        archive = self.raw_zip.read_bytes()
        status, stdout, report = self.run_cli()
        self.assertEqual(status, 0, report)
        summary = self.output / f"simulation_summary_{artifact}.csv"
        self.assertEqual(stdout, f"{summary}\n")
        extracted = {path.name: path.read_bytes() for path in self.output.iterdir()}
        self.assertEqual(extracted, members)
        self.assertEqual(self.raw_zip.read_bytes(), archive)
        return report

    def assert_rejected(self, reason: str, source: str = SOURCE) -> None:
        """A rejection names its reason and leaves every existing path as it was."""
        before = self.snapshot()
        status, stdout, report = self.run_cli(source)
        self.assertEqual(status, 1, report)
        self.assertEqual(stdout, "")
        self.assertIn(reason, report)
        self.assertEqual(self.snapshot(), before)

    def test_ordinary_flat_raw_zip_is_verified_and_extracted(self) -> None:
        files, manifest = native_run()
        members = raw_members(files, manifest)
        write_zip(self.raw_zip, members)

        report = self.assert_prepared(members)

        for name in files:
            self.assertIn(f"verified {name} ", report)
        self.assertIn(f"manifest {MANIFEST} ", report)
        for name in ("run_manifest.json", "amr_progress.json"):
            self.assertIn(f"copied {name} ", report)

    def test_zip64_archive_is_read_in_bounded_chunks(self) -> None:
        members = raw_members(*native_run())
        # A tiny limit makes zipfile write real ZIP64 records for inert data.
        with mock.patch.object(zipfile, "ZIP64_LIMIT", 4):
            write_zip(self.raw_zip, members)
        raw = self.raw_zip.read_bytes()
        self.assertEqual(raw[-98:-94], b"PK\x06\x06")  # ZIP64 end record
        self.assertEqual(raw[-42:-38], b"PK\x06\x07")  # ZIP64 end locator
        with zipfile.ZipFile(self.raw_zip) as archive:
            for info in archive.infolist():  # sizes live in a ZIP64 extra field
                self.assertEqual(info.extra[:2], b"\x01\x00", info.filename)

        with mock.patch.object(prepare, "CHUNK_BYTES", 5):
            self.assert_prepared(members)

    def test_repeat_runs_and_declared_settings_files_are_verified(self) -> None:
        artifact = "000042_repeat_3"
        files, manifest = native_run(artifact, regional=False)
        settings = {
            "editable_settings": f"amr-run-settings_{artifact}.json",
            "native_config": f"amr-v3-run-config_{artifact}.json",
        }
        for key, name in settings.items():
            files[name] = json.dumps({"fixture": key}).encode()
            manifest[key] = {"file": _identity(files[name]), "name": name}
        members = raw_members(files, manifest, artifact)
        write_zip(self.raw_zip, members)

        report = self.assert_prepared(members, artifact)

        for name in files:
            self.assertIn(f"verified {name} ", report)

    def test_committed_toml_is_bound_to_the_run_and_verified(self) -> None:
        files, manifest = native_run()
        name = f"amr-config_{ARTIFACT}.toml"
        config = b"[run]\nworkers = 4\n"
        manifest["editable_settings"] = {"name": name, "file": _identity(config)}
        members = raw_members({**files, name: config}, manifest)
        write_zip(self.raw_zip, {**members, name: config.replace(b"4", b"8")})
        self.assert_rejected(f"{name} does not match {MANIFEST}")

        write_zip(self.raw_zip, {**members, f"amr-run-settings_{ARTIFACT}.json": b"{}"})
        self.assert_rejected("does not declare")

        write_zip(self.raw_zip, members)
        self.assertIn(f"verified {name} ", self.assert_prepared(members))

    def test_source_commit_must_be_full_and_match_the_run_manifest(self) -> None:
        write_zip(self.raw_zip, raw_members(*native_run()))
        other = "f" * 40
        self.assert_rejected(
            f"records source commit {SOURCE}, not the expected {other}", other
        )
        for source in (SOURCE[:12], SOURCE.upper(), SOURCE + "0"):
            with self.subTest(source=source):
                self.assert_rejected("--source-commit must be the full", source)

    def test_source_commit_option_is_required(self) -> None:
        write_zip(self.raw_zip, raw_members(*native_run()))
        before = self.snapshot()
        argv = ["prepare_job_runner_outputs.py", str(self.raw_zip), str(self.output)]
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as raised:
            prepare.main(argv)
        self.assertEqual(raised.exception.code, 2)
        self.assertEqual(self.snapshot(), before)

    def test_malformed_run_manifests_are_rejected(self) -> None:
        summary = f"does not declare simulation_summary_{ARTIFACT}.csv"
        config = f"does not declare amr-v3-effective-config_{ARTIFACT}.json"
        commit = "does not record a full source commit"
        outputs = "must declare a full output"
        remove = object()
        # Each case sets, or removes, the manifest value at one key path.
        cases = (
            (("schema",), "amr.v3-run-config.v1", NOT_A_MANIFEST),
            (("source_commit",), remove, commit),
            (("source_commit",), SOURCE[:39], commit),
            (("outputs",), remove, outputs),
            (("outputs", "full"), None, outputs),
            (("outputs", "journeys"), None, outputs),
            (("outputs", "full"), ["a.csv"], summary),
            (("outputs", "full", "name"), "simulation_summary_000001.csv", summary),
            (("outputs", "full", "bytes"), "24", summary),
            (("outputs", "full", "bytes"), True, summary),
            (("outputs", "full", "sha256"), "A" * 64, summary),
            (("editable_settings",), {"name": "amr-config_000001.toml", "file": _identity(b"")}, "does not declare amr-config_"),
            (("effective_config",), "config.json", config),
            (("effective_config", "name"), "config.json", config),
            (("effective_config", "file"), remove, config),
        )
        for path, value, reason in cases:
            with self.subTest(path=path, value=value):
                files, manifest = native_run()
                parent = manifest
                for key in path[:-1]:
                    parent = parent[key]
                if value is remove:
                    del parent[path[-1]]
                else:
                    parent[path[-1]] = value
                write_zip(self.raw_zip, raw_members(files, manifest))
                self.assert_rejected(reason)

        members = raw_members(*native_run())
        for raw, reason in ((b"{", "is not valid JSON"), (b"[]", NOT_A_MANIFEST)):
            with self.subTest(raw=raw):
                write_zip(self.raw_zip, {**members, MANIFEST: raw})
                self.assert_rejected(reason)
        write_zip(self.raw_zip, members)
        with mock.patch.object(prepare, "MANIFEST_BYTES_LIMIT", 16):
            self.assert_rejected(f"{MANIFEST} is larger than 16 bytes")

    def test_identity_must_match_run_and_repeat_before_extraction(self) -> None:
        artifact = "000001_repeat_2"
        for key, value in (
            ("artifact_id", "000001"), ("run_id", 2), ("run_id", True),
            ("repeat_id", 0), ("repeat_id", 2.0),
        ):
            with self.subTest(key=key, value=value):
                files, manifest = native_run(artifact)
                manifest["identity"][key] = value
                write_zip(self.raw_zip, raw_members(files, manifest, artifact))
                with mock.patch.object(prepare, "_extract", side_effect=AssertionError("early extraction")):
                    self.assert_rejected("run or repeat identity")

    def test_exactly_one_run_manifest_is_required(self) -> None:
        members = raw_members(*native_run())
        job_runner_manifest_only = dict(members)
        del job_runner_manifest_only[MANIFEST]
        write_zip(self.raw_zip, job_runner_manifest_only)
        self.assert_rejected("exactly one run_manifest_<id>.json, found none")

        repeat = "000042_repeat_3"
        two_runs = {**members, **raw_members(*native_run(repeat), repeat)}
        write_zip(self.raw_zip, two_runs)
        self.assert_rejected(f"found {MANIFEST}, run_manifest_{repeat}.json")

    def test_changed_declared_files_are_rejected(self) -> None:
        files, manifest = native_run()
        for name, data in files.items():
            changes = {
                "same size": (
                    bytes([data[0] ^ 1]) + data[1:],
                    f"{name} does not match {MANIFEST}",
                ),
                "other size": (
                    data + b"\n",
                    f"{name} is {len(data) + 1} bytes in the archive, but",
                ),
            }
            for label, (changed, reason) in changes.items():
                with self.subTest(name=name, change=label):
                    members = raw_members({**files, name: changed}, manifest)
                    write_zip(self.raw_zip, members)
                    self.assert_rejected(reason)

    def test_missing_declared_files_are_rejected(self) -> None:
        files, manifest = native_run()
        for name in files:
            with self.subTest(name=name):
                members = raw_members(files, manifest)
                del members[name]
                write_zip(self.raw_zip, members)
                self.assert_rejected(f"lacks files that {MANIFEST} declares: {name}")

    def test_run_files_the_manifest_does_not_declare_are_rejected(self) -> None:
        members = raw_members(*native_run(regional=False))
        undeclared = (
            f"regional_resistance_{ARTIFACT}.csv",  # the manifest records null
            f"scoped_deaths_{ARTIFACT}.csv",
            f"amr-run-settings_{ARTIFACT}.json",
            f"amr-config_{ARTIFACT}.toml",
            "simulation_summary_000001.csv",  # another run without its manifest
        )
        for name in undeclared:
            with self.subTest(name=name):
                write_zip(self.raw_zip, {**members, name: b"time_step,value\n0,9\n"})
                self.assert_rejected(f"does not declare: {name}")

    def test_entries_that_are_not_plain_flat_files_are_rejected(self) -> None:
        members = list(raw_members(*native_run()).items())
        unsafe_names = (
            "../escape.json",
            str(self.root / "absolute.json"),
            "nested/file.json",
            "folder/",
            "..\\escape.json",
            "C:escape.json",
            ".hidden.json",
            "-option.json",
            "two words.json",
            "caf" + chr(0xE9) + ".json",  # a non-ASCII letter
        )
        for name in unsafe_names:
            with self.subTest(name=name):
                write_zip(self.raw_zip, [*members, (name, b"{}")])
                self.assert_rejected("is not a flat file name")

        special_entries = {
            "symbolic link": (stat.S_IFLNK | 0o777) << 16,
            "directory": (stat.S_IFDIR | 0o755) << 16,
            "named pipe": (stat.S_IFIFO | 0o644) << 16,
            "MS-DOS directory": 0x10,
        }
        for label, external_attr in special_entries.items():
            with self.subTest(entry=label):
                info = zipfile.ZipInfo("entry.json")
                info.external_attr = external_attr
                write_zip(self.raw_zip, [*members, (info, b"{}")])
                self.assert_rejected("is a directory, link or other special entry")

        write_zip(self.raw_zip, {"amr_progress.json": JOB_RUNNER_PROGRESS})
        raw = bytearray(self.raw_zip.read_bytes())
        raw[raw.rindex(b"PK\x01\x02") + 8] |= 0x01  # general-purpose bit 0
        self.raw_zip.write_bytes(raw)
        self.assert_rejected("is encrypted")

    def test_colliding_entry_names_are_rejected(self) -> None:
        members = list(raw_members(*native_run()).items())
        for name in ("amr_progress.json", "AMR_PROGRESS.JSON"):
            with self.subTest(name=name):
                write_zip(self.raw_zip, [*members, (name, b"{}")])
                self.assert_rejected("occurs more than once")

    def test_existing_destinations_are_never_written(self) -> None:
        write_zip(self.raw_zip, raw_members(*native_run()))
        self.output.mkdir()
        notes = self.output / "notes.txt"
        notes.write_bytes(b"existing user data\n")
        self.assert_rejected("already exists")  # a directory with user data
        notes.unlink()
        self.assert_rejected("already exists")  # an empty directory
        self.output.rmdir()
        self.output.write_bytes(b"existing user file\n")
        self.assert_rejected("already exists")  # a file
        self.output.unlink()
        if os.name != "nt":
            self.output.symlink_to(self.root / "elsewhere")
            self.assert_rejected("already exists")  # a dangling symbolic link
            self.assertFalse((self.root / "elsewhere").exists())
            self.output.unlink()

        self.output = self.root / "absent" / "prepared"
        self.assert_rejected("ERROR: ")  # the parent directory is not created

    def test_unreadable_archives_are_reported(self) -> None:
        self.assert_rejected("ERROR: ")  # RAW_ZIP does not exist
        self.raw_zip.write_bytes(b"not a ZIP archive")
        self.assert_rejected("as a ZIP archive")

    def test_corrupt_entry_data_is_rejected_and_cleaned_up(self) -> None:
        members = raw_members(*native_run())
        write_zip(self.raw_zip, members, zipfile.ZIP_STORED)
        raw = self.raw_zip.read_bytes()
        self.assertEqual(raw.count(JOB_RUNNER_PROGRESS), 1)
        corrupt = raw.replace(JOB_RUNNER_PROGRESS, JOB_RUNNER_PROGRESS[::-1])
        self.raw_zip.write_bytes(corrupt)
        # The last entry fails its CRC-32 after every other file was extracted.
        self.assert_rejected("cannot read amr_progress.json from the archive")

    def test_utility_only_reads_archives_and_creates_new_files(self) -> None:
        tree = ast.parse(Path(prepare.__file__).read_text(encoding="utf-8"))
        imported, os_uses, calls = set(), set(), set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                imported.update(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                imported.add(node.module)
            elif isinstance(node, ast.Attribute):
                if isinstance(node.value, ast.Name) and node.value.id == "os":
                    os_uses.add(node.attr)
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                calls.add(node.func.id)
        standard_library = {
            "__future__",
            "argparse",
            "collections.abc",
            "contextlib",
            "hashlib",
            "json",
            "os",
            "pathlib",
            "re",
            "stat",
            "sys",
            "zipfile",
        }
        self.assertLessEqual(imported, standard_library)
        self.assertLessEqual(os_uses, {"PathLike", "mkdir", "path", "rmdir", "unlink"})
        self.assertFalse(calls & {"__import__", "compile", "eval", "exec"})


if __name__ == "__main__":
    unittest.main()
