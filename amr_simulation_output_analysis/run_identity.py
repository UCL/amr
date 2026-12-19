"""Parse completed simulation artifact identities without conflating row run IDs."""

from __future__ import annotations

import os
from pathlib import PurePath
import re


_ARTIFACT_TOKEN = r"[0-9]{6,7}(?:_repeat_[1-9][0-9]*)?"
_BARE_ARTIFACT = re.compile(rf"^{_ARTIFACT_TOKEN}$")
_SIMULATION_NAME = re.compile(rf"^simulation_summary_({_ARTIFACT_TOKEN})$")
_CALIBRATION_NAME = re.compile(
    rf"^calibration_summary_[A-Za-z_\-]*({_ARTIFACT_TOKEN})$"
)
_LEGACY_IDENTIFIER = re.compile(r"(?<![0-9])([0-9]{6,7})(?![0-9])")


def extract_run_artifact_id(path: str | os.PathLike[str] | None) -> str | None:
    """Return the complete numeric/repeat token from a completed artifact name.

    Unknown caller-chosen names remain supported by returning None. Names that
    use the reserved repeat marker malformedly never fall back to a base ID.
    """
    if path is None:
        return None
    name = re.split(r"[/\\]", os.fspath(path))[-1]
    if not name:
        return None
    suffix = PurePath(name).suffix.lower()
    if suffix not in {"", ".csv", ".txt"}:
        return None
    stem = PurePath(name).stem if suffix else name
    if not suffix and _BARE_ARTIFACT.fullmatch(stem):
        return stem
    if suffix in {"", ".csv"}:
        match = _SIMULATION_NAME.fullmatch(stem)
        if match:
            return match.group(1)
    if suffix in {"", ".txt"}:
        match = _CALIBRATION_NAME.fullmatch(stem)
        if match:
            return match.group(1)
    if "repeat" in stem.casefold():
        return None
    match = _LEGACY_IDENTIFIER.search(stem)
    return match.group(1) if match else None


def validated_run_artifact_id(
    path: str | os.PathLike[str] | None,
) -> str | None:
    """Return an artifact ID, rejecting malformed uses of the repeat marker."""
    artifact_id = extract_run_artifact_id(path)
    if artifact_id is None and path is not None:
        name = re.split(r"[/\\]", os.fspath(path))[-1]
        if "repeat" in name.casefold():
            raise ValueError(
                "Artifact name uses the reserved repeat marker but is not a "
                "valid positive _repeat_N identity: "
                f"{name}"
            )
    return artifact_id
