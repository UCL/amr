"""Verified frozen reference inputs for the AMR calibration summary.

The manifest describes a report definition, independent of the simulator
version. Updating references requires reviewing the set together, issuing a
new definition ID and pinning the new manifest here.
"""

from __future__ import annotations

import hashlib
import io
import json
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = Path("data/v3")
# The frozen references and CSV axes keep this slot. Apply the exclusion only to comparisons.
TOPICAL_ONLY_DRUGS = frozenset({"retapamulin"})
MANIFEST = "v3_summary_references_v2.json"
MANIFEST_SHA256 = "3979c83d7fc8cf2da033fd2144c70b813b88831fc8727b037d19d001d5447373"


class ReportInputError(ValueError):
    """The installed references cannot support this version of the summary."""


@dataclass(frozen=True)
class ReportInputs:
    """One verified snapshot. CSV readers never reopen files after validation."""

    definition: str
    directory: Path
    targets: dict
    _tables: dict[str, bytes]

    def path(self, reference: str) -> Path:
        """Resolve a data/ path from the pinned JSON within this reference set."""
        name = Path(reference).name
        if reference != f"data/{name}" or name not in self._tables:
            raise ReportInputError("The calibration JSON points outside its reference set.")
        return self.directory / name

    def csv(self, name: str) -> io.BytesIO:
        """Give each reader an independent cursor on the verified file bytes."""
        return io.BytesIO(self._tables[name])


def _read(directory: Path, name: str, digest: str, size: int | None = None) -> bytes:
    path = directory / name
    label = (DATA_DIR / name).as_posix()
    recovery = "Restore the complete data directory from the same model revision."
    try:
        if path.is_symlink() or not path.is_file():
            raise ReportInputError(f"Missing or invalid reference file {label}. {recovery}")
        with path.open("rb") as source:
            # Bound reads even when the installed file was accidentally replaced.
            content = source.read((size if size is not None else 65536) + 1)
    except OSError as error:
        raise ReportInputError(f"Cannot read reference file {label}. {recovery}") from error
    if (size is not None and len(content) != size) or hashlib.sha256(content).hexdigest() != digest:
        raise ReportInputError(f"Reference file {label} failed SHA-256 verification. {recovery}")
    return content


def reject_unversioned_matrix(root: Path = REPO_ROOT) -> None:
    """Disallow a historical optional input that could silently change exclusions.

    To reintroduce the matrix, bind it in a new manifest and read the verified
    bytes in both the summary and Figure 2. Keep this definition reproducible.
    """
    matrix = root / DATA_DIR / "potency_audit_matrix.csv"
    if matrix.exists() or matrix.is_symlink():
        raise ReportInputError(
            f"{DATA_DIR.as_posix()}/{matrix.name} is outside the summary reference set. "
            "Restore the complete data directory from the same model revision."
        )


def load_report_inputs(root: Path = REPO_ROOT) -> ReportInputs:
    """Verify the manifest and every input before any report work begins."""
    directory = root.resolve() / DATA_DIR
    if directory.resolve() != directory:
        raise ReportInputError("The reference data directory must be part of the model checkout.")
    reject_unversioned_matrix(root)
    manifest = json.loads(_read(directory, MANIFEST, MANIFEST_SHA256))
    files = {
        name: _read(directory, name, entry["sha256"], entry["bytes"])
        for name, entry in manifest["files"].items()
    }
    targets = json.loads(files.pop("calibration_targets.json"))
    return ReportInputs(manifest["id"], directory, targets, files)
