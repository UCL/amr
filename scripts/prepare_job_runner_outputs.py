#!/usr/bin/env python3
r"""Verify and extract one Job Runner raw-output ZIP for the standalone analysis.

    PYTHON scripts/prepare_job_runner_outputs.py RAW_ZIP NEW_OUTPUT_DIRECTORY \
        --source-commit TRUSTED_FULL_SHA

RAW_ZIP holds one AMR run as flat files, with a single run_manifest_<id>.json
and every file that manifest declares. The manifest must record
TRUSTED_FULL_SHA as its source commit. Each declared file must carry its
registered name and match the declared size and SHA-256 while it is streamed
into NEW_OUTPUT_DIRECTORY, which this utility creates and which must not exist
yet. Other files, such as Job Runner's run_manifest.json and amr_progress.json,
are copied and reported as unchecked.

The ZIP is only read, and nothing is run, installed or fetched. A failure
removes everything this run created and exits with status 1. On success the
absolute path of the verified simulation_summary_<id>.csv is the only line on
standard output. The report goes to standard error.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import re
import stat
import sys
import zipfile
from collections.abc import Iterator
from pathlib import Path

sys.dont_write_bytecode = True

MANIFEST_SCHEMA = "amr.v3-run-manifest.v1"
MANIFEST_BYTES_LIMIT = 1 << 20
CHUNK_BYTES = 1 << 20

COMMIT = re.compile(r"[0-9a-f]{40}")
SHA256 = re.compile(r"[0-9a-f]{64}")
PLAIN_NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9._-]*")
ARTIFACT = r"[0-9]{6,7}(?:_repeat_[1-9][0-9]*)?"

# Registered run file names: src/engine_v3/full_horizon.rs writes them and the
# analysis finds companions by them. OUTPUT_NAMES is keyed by the manifest's
# "outputs" kinds, each null or {name, rows, columns, bytes, sha256}.
# SETTINGS_NAMES is keyed by optional top-level manifest keys, each
# {"file": {bytes, sha256}, "name": ...}.
MANIFEST_NAME = "run_manifest_{}.json"
OUTPUT_NAMES = {
    "full": "simulation_summary_{}.csv",
    "regional_resistance": "regional_resistance_{}.csv",
    "scoped_deaths": "scoped_deaths_{}.csv",
}
SETTINGS_NAMES = {
    "effective_config": ("amr-v3-effective-config_{}.json",),
    # Standalone runs publish either the committed TOML or a one-off JSON.
    "editable_settings": ("amr-config_{}.toml", "amr-run-settings_{}.json"),
    "native_config": ("amr-v3-run-config_{}.json",),
}
RUN_NAMES = {key: (name,) for key, name in OUTPUT_NAMES.items()} | SETTINGS_NAMES


def _name_pattern(template: str, artifact: str) -> str:
    """Return a regular expression for a registered name with that run ID."""
    return re.escape(template).replace(r"\{\}", artifact)


MANIFEST_FILE = re.compile(_name_pattern(MANIFEST_NAME, f"({ARTIFACT})"))
# A registered name with any run ID. The archive may hold such a file only if
# its single run manifest declares it.
RUN_FILE = re.compile(
    "|".join(
        _name_pattern(name, f"(?:{ARTIFACT})")
        for templates in ((MANIFEST_NAME,), *RUN_NAMES.values())
        for name in templates
    )
)


class PrepareError(RuntimeError):
    """The raw ZIP cannot be prepared as one verified run."""


def _note(message: str) -> None:
    print(message, file=sys.stderr)


def _chunks(archive: zipfile.ZipFile, info: zipfile.ZipInfo) -> Iterator[bytes]:
    """Yield one entry in bounded pieces. zipfile checks its CRC-32 at the end."""
    try:
        with archive.open(info) as stream:
            while chunk := stream.read(CHUNK_BYTES):
                yield chunk
    except Exception as error:  # zipfile and its codecs raise unrelated types
        reason = str(error) or type(error).__name__
        raise PrepareError(
            f"cannot read {info.filename} from the archive: {reason}"
        ) from error


def _members(archive: zipfile.ZipFile) -> dict[str, zipfile.ZipInfo]:
    """Return the entries by name, accepting only distinct plain regular files."""
    members: dict[str, zipfile.ZipInfo] = {}
    folded: set[str] = set()
    for info in archive.infolist():
        name = info.orig_filename
        kind = stat.S_IFMT(info.external_attr >> 16)
        if PLAIN_NAME.fullmatch(name) is None:
            problem = (
                "is not a flat file name of ASCII letters, digits, '.', '_' and '-' "
                "that starts with a letter, digit or '_'"
            )
        elif info.external_attr & 0x10 or kind not in (0, stat.S_IFREG):
            problem = "is a directory, link or other special entry"
        elif info.flag_bits & 0x1:
            problem = "is encrypted"
        elif name.lower() in folded:
            problem = "occurs more than once (letter case ignored)"
        else:
            folded.add(name.lower())
            members[name] = info
            continue
        raise PrepareError(f"archive entry {name!r} {problem}")
    return members


def _load_manifest(
    archive: zipfile.ZipFile, info: zipfile.ZipInfo
) -> tuple[dict, tuple[int, str]]:
    """Return the parsed run manifest with the size and SHA-256 of its bytes."""
    name = info.filename
    if info.file_size > MANIFEST_BYTES_LIMIT:
        raise PrepareError(f"{name} is larger than {MANIFEST_BYTES_LIMIT} bytes")
    raw = b"".join(_chunks(archive, info))
    try:
        manifest = json.loads(raw)
    except (ValueError, RecursionError) as error:
        raise PrepareError(f"{name} is not valid JSON: {error}") from error
    if not isinstance(manifest, dict) or manifest.get("schema") != MANIFEST_SCHEMA:
        raise PrepareError(f"{name} is not an {MANIFEST_SCHEMA} run manifest")
    return manifest, (len(raw), hashlib.sha256(raw).hexdigest())


def _check_manifest_identity(manifest: dict, name: str, artifact: str) -> None:
    """Check the native identity before extracting any potentially large files."""
    identity = manifest.get("identity")
    run, _, repeat = artifact.partition("_repeat_")
    if (
        "schema_version" in manifest or "producer" in manifest
        or not isinstance(identity, dict)
        or identity.get("artifact_id") != artifact
        or type(identity.get("run_id")) is not int
        or type(identity.get("repeat_id")) is not int
        or not 1 <= identity["run_id"] <= 1_000_000
        or not 0 <= identity["repeat_id"] <= 0xFFFF_FFFF
        or f"{identity['run_id']:06d}" != run
        or str(identity["repeat_id"]) != (repeat or "0")
    ):
        raise PrepareError(f"{name} has a native run or repeat identity that does not match its name")


def _declared_files(
    manifest: dict, manifest_name: str, artifact: str
) -> dict[str, tuple[int, str]]:
    """Return the declared size and SHA-256 of each file the run published."""
    outputs = manifest.get("outputs")
    if (
        not isinstance(outputs, dict)
        or outputs.get("full") is None
        or set(outputs) - set(OUTPUT_NAMES)
    ):
        raise PrepareError(
            f"{manifest_name} must declare a full output and no output kinds "
            f"other than {', '.join(OUTPUT_NAMES)}"
        )
    declared: dict[str, tuple[int, str]] = {}
    for key, templates in RUN_NAMES.items():
        descriptor = (outputs if key in OUTPUT_NAMES else manifest).get(key)
        if descriptor is None:
            continue  # this run did not publish the file
        allowed = tuple(template.format(artifact) for template in templates)
        name = descriptor.get("name") if isinstance(descriptor, dict) else None
        identity = descriptor
        if key in SETTINGS_NAMES and isinstance(descriptor, dict):
            identity = descriptor.get("file")
        if (
            name not in allowed
            or not isinstance(identity, dict)
            or type(identity.get("bytes")) is not int
            or not isinstance(identity.get("sha256"), str)
            or SHA256.fullmatch(identity["sha256"]) is None
        ):
            raise PrepareError(
                f"{manifest_name} does not declare {' or '.join(allowed)} with its exact name, "
                "bytes and sha256"
            )
        declared[name] = (identity["bytes"], identity["sha256"])
    return declared


def _extract(
    archive: zipfile.ZipFile, info: zipfile.ZipInfo, target: str, created: list[str]
) -> tuple[int, str]:
    """Stream one entry into a new file and return its size and SHA-256."""
    digest = hashlib.sha256()
    size = 0
    with open(target, "xb") as sink:
        created.append(target)
        for chunk in _chunks(archive, info):
            digest.update(chunk)
            sink.write(chunk)
            size += len(chunk)
    return size, digest.hexdigest()


def _discard(output: str | os.PathLike[str], created: list[str]) -> None:
    """Remove only what this run created, so a failure leaves no partial output."""
    for path in created:
        with contextlib.suppress(OSError):
            os.unlink(path)
    with contextlib.suppress(OSError):
        os.rmdir(output)
    if os.path.lexists(output):
        _note(f"WARNING: could not remove the incomplete {output}; delete it")


def prepare(
    raw_zip: str | os.PathLike[str],
    output: str | os.PathLike[str],
    source_commit: str,
) -> Path:
    """Verify raw_zip, extract it into the new directory output and return the
    absolute path of the verified summary CSV."""
    if COMMIT.fullmatch(source_commit) is None:
        raise PrepareError(
            "--source-commit must be the full 40-character lowercase hexadecimal "
            "commit ID"
        )
    try:
        archive = zipfile.ZipFile(raw_zip)
    except (zipfile.BadZipFile, NotImplementedError, ValueError) as error:
        raise PrepareError(
            f"cannot read {raw_zip} as a ZIP archive: {error}"
        ) from error
    with archive:
        members = _members(archive)
        manifests = [name for name in members if MANIFEST_FILE.fullmatch(name)]
        if len(manifests) != 1:
            raise PrepareError(
                "the archive must hold exactly one run_manifest_<id>.json, found "
                + (", ".join(manifests) or "none")
            )
        manifest_name = manifests[0]
        artifact = MANIFEST_FILE.fullmatch(manifest_name)[1]
        manifest, manifest_identity = _load_manifest(archive, members[manifest_name])
        recorded = manifest.get("source_commit")
        if not isinstance(recorded, str) or COMMIT.fullmatch(recorded) is None:
            raise PrepareError(
                f"{manifest_name} does not record a full source commit"
            )
        if recorded != source_commit:
            raise PrepareError(
                f"{manifest_name} records source commit {recorded}, not the "
                f"expected {source_commit}"
            )

        _check_manifest_identity(manifest, manifest_name, artifact)
        expected = _declared_files(manifest, manifest_name, artifact)
        expected[manifest_name] = manifest_identity
        missing = sorted(set(expected) - set(members))
        if missing:
            raise PrepareError(
                f"the archive lacks files that {manifest_name} declares: "
                + ", ".join(missing)
            )
        undeclared = sorted(
            name
            for name in members
            if RUN_FILE.fullmatch(name) and name not in expected
        )
        if undeclared:
            raise PrepareError(
                f"the archive holds run files that {manifest_name} does not "
                "declare: " + ", ".join(undeclared)
            )
        for name, (size, _) in expected.items():
            if members[name].file_size != size:
                raise PrepareError(
                    f"{name} is {members[name].file_size} bytes in the archive, but "
                    f"{manifest_name} declares {size}"
                )

        created: list[str] = []
        try:
            os.mkdir(output)
        except FileExistsError:
            raise PrepareError(
                f"{output} already exists; name a new output directory"
            ) from None
        try:
            _note(
                f"{manifest_name} records source commit {source_commit}; "
                f"extracting {len(members)} files"
            )
            for name, info in members.items():
                actual = _extract(archive, info, os.path.join(output, name), created)
                if name not in expected:
                    _note(f"copied {name} (unchecked, not in the run manifest)")
                elif actual != expected[name]:
                    raise PrepareError(
                        "{} does not match {}: expected {} bytes with sha256 {}, "
                        "extracted {} bytes with sha256 {}".format(
                            name, manifest_name, *expected[name], *actual
                        )
                    )
                else:
                    label = "manifest" if name == manifest_name else "verified"
                    _note("{} {} ({} bytes, sha256 {})".format(label, name, *actual))
        except BaseException:
            _discard(output, created)
            raise

    summary = Path(output).resolve() / OUTPUT_NAMES["full"].format(artifact)
    _note(f"Run {artifact} is verified in {summary.parent}. Summary CSV:")
    return summary


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "raw_zip", metavar="RAW_ZIP", help="raw-output ZIP from Job Runner; only read"
    )
    parser.add_argument(
        "output",
        metavar="NEW_OUTPUT_DIRECTORY",
        help="directory to create for the extracted run; it must not exist",
    )
    parser.add_argument(
        "--source-commit",
        required=True,
        metavar="TRUSTED_FULL_SHA",
        help="full 40-character commit ID that the run manifest must record",
    )
    args = parser.parse_args(argv[1:])
    try:
        summary = prepare(args.raw_zip, args.output, args.source_commit)
    except (PrepareError, OSError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    print(summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
