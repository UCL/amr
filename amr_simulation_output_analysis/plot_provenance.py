"""Restrict native v3 plot inputs to fields collected or derived by that producer."""

from __future__ import annotations

from contextlib import contextmanager
import csv
import hashlib
from dataclasses import dataclass
from functools import cache
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from . import node_analysis_protocol as protocol
from .cache_provenance import SourceChangedError, assert_source_unchanged, source_fingerprint


logger = logging.getLogger(__name__)
_MAPPING = Path(__file__).resolve().parents[1] / "docs/v1_current_v3_full_field_mapping.tsv"
_SCHEMA_COLUMNS = 64_880


class NativeInputError(ValueError):
    """The selected native inputs cannot support either plots or a summary."""


def check_run_rows(frame: pd.DataFrame, expected_run_id: int | None = None) -> None:
    """Check the projected columns before filtering, deriving or smoothing rows."""
    if expected_run_id is None:
        # A standalone preview need not carry native metadata. When the
        # source identifies a run, a rolling series must stay within it.
        if "run_id" in frame:
            ids = frame["run_id"]
            if not isinstance(ids, pd.Series) or ids.isna().any() or ids.nunique() > 1:
                raise ValueError("Cannot combine missing or mixed run IDs in one plot")
        return

    # The writer emits integer fields on every row. In particular, booleans
    # and missing values must not compare equal to policy 0 or run ID 1.
    for name, expected, label in (
        ("run_id", expected_run_id, "run IDs"),
        ("simulation_summary_schema_version", 18, "schema versions"),
        ("policy_option", 0, "policy options"),
    ):
        values = frame.get(name)
        if (
            not isinstance(values, pd.Series) or values.empty
            or not pd.api.types.is_integer_dtype(values.dtype)
            or not values.eq(expected).fillna(False).all()
        ):
            raise NativeInputError(f"CSV {label} must all match native {name}={expected}")


def single_policy_plot_rows(frame: pd.DataFrame) -> pd.DataFrame:
    """Put one history in chronological order before any rolling window."""
    if "policy_option" in frame and frame["policy_option"].nunique(dropna=False) > 1:
        raise ValueError(
            "Detail plots require one policy per input. Use the original Git revision "
            "and environment for historical policy comparisons."
        )
    clock = next((key for key in ("time_step", "time_in_years") if key in frame), None)
    if clock is not None:
        times = pd.to_numeric(frame[clock], errors="coerce")
        if times.isna().any() or not np.isfinite(times).all():
            raise ValueError(f"Expected finite {clock} values for plot ordering")
        if not times.is_monotonic_increasing:
            # Row labels can repeat when historical policy frames are combined.
            order = times.to_numpy().argsort(kind="stable")
            return frame.iloc[order].reset_index(drop=True)
    return frame if frame.index.is_unique else frame.reset_index(drop=True)


def check_snapshot_rows(frame: pd.DataFrame, expected_run_id: int | None) -> None:
    # Figure 12 uses the same snapshot path during the verified plot callback.
    source = protocol.verified_plot_source.get()
    if expected_run_id is None:
        expected_run_id = source.run_id if source is not None else protocol.verified_summary_run_id.get()
    if expected_run_id is not None:
        check_run_rows(frame, expected_run_id)


@dataclass(frozen=True)
class NativePlotColumns:
    run_id: int
    sha256: str
    unavailable: frozenset[str]


@cache
def _full_schema() -> tuple[tuple[str, ...], frozenset[str]]:
    """Load the canonical header and its reviewed column families once."""
    header = (_MAPPING.parents[1] / "inputs/full-output-header.csv").read_bytes()
    if hashlib.sha256(header).hexdigest() != "851308f970219dd05e1c13027d83a5afb3a0b029bbd7125136a548fab9c977d9":
        raise NativeInputError("Unexpected schema-18 CSV header")
    names = tuple(header.decode("utf-8").rstrip("\n").split(","))
    table = _MAPPING.read_bytes()
    if hashlib.sha256(table).hexdigest() != "788e3895e58d63a0c0567a59869b9261e0f6250ed8d55f7f222acc18c46f1887":
        raise NativeInputError("Unexpected schema-18 field definitions")
    seen = set()
    unavailable = set()
    for row in csv.DictReader(table.decode("utf-8").splitlines(), delimiter="\t"):
        start = int(row["first_index"])
        if names[start] != row["first_column"]:
            raise NativeInputError(f"Incorrect first column for {row['record_id']}")
        for block in range(int(row["blocks"])):
            base = start + block * int(row["block_stride"])
            for offset in range(int(row["width"])):
                index = base + offset * int(row["step"])
                if index in seen or not 0 <= index < len(names):
                    raise NativeInputError(f"Invalid schema-18 field position {index}")
                seen.add(index)
                if row["status_class"] == "compatibility-zero":
                    unavailable.add(names[index])
    if len(seen) != len(names) or len(names) != _SCHEMA_COLUMNS or len(unavailable) != 4_285:
        raise NativeInputError("Incomplete schema-18 field definitions")
    return names, frozenset(unavailable)


def _standalone_source(path: Path, files: dict[Path, dict | None]) -> protocol.VerifiedPlotSource | None:
    """Bind available native CSVs to the same manifest. CSV-only input remains supported."""
    match = protocol.CSV_NAME.fullmatch(path.name)
    if match is None:
        return None
    sibling = path.with_name(f"run_manifest_{match[1]}.json")
    if not sibling.exists():
        return None
    manifest_source = source_fingerprint(sibling)
    manifest = protocol._read_json(sibling)
    assert_source_unchanged(sibling, manifest_source)
    if manifest.get("schema") != protocol.NATIVE_SCHEMA:
        return None
    identity = manifest.get("identity")
    outputs = manifest.get("outputs")
    files[sibling] = manifest_source
    full = outputs.get("full") if isinstance(outputs, dict) else None
    fingerprint = source_fingerprint(path)
    digests = protocol.NativeDigests(path, outputs)
    if (
        "schema_version" in manifest or "producer" in manifest
        or not protocol.matches_native_artifact(identity, match[1])
        or not isinstance(full, dict) or full.get("name") != path.name
        or type(full.get("columns")) is not int or full["columns"] != _SCHEMA_COLUMNS
        or type(full.get("bytes")) is not int or full["bytes"] != fingerprint["st_size"]
        or full.get("sha256") != digests.digest(path, fingerprint)
    ):
        raise NativeInputError(f"Native manifest {sibling.name} does not match {path.name}")
    assert_source_unchanged(path, fingerprint)
    files[path] = fingerprint
    for kind in ("regional_resistance", "scoped_deaths"):
        companion = path.with_name(f"{kind}_{match[1]}.csv")
        if not companion.exists():
            if digests.regional is not None and companion == digests.regional[0]:
                raise SourceChangedError(f"Source disappeared while verifying: {companion}")
            # Early downloads and runs without optional outputs may lack companions.
            files[companion] = None
            continue
        descriptor = outputs.get(kind)
        info = source_fingerprint(companion)
        if (
            not isinstance(descriptor, dict) or descriptor.get("name") != companion.name
            or type(descriptor.get("bytes")) is not int or descriptor["bytes"] != info["st_size"]
            or descriptor.get("sha256") != digests.digest(companion, info)
        ):
            raise NativeInputError(f"Native manifest {sibling.name} does not match {companion.name}")
        assert_source_unchanged(companion, info)
        files[companion] = {**info, "sha256": descriptor["sha256"]}
    inputs = manifest.get("model_inputs")
    resolved = inputs.get("resolved_identity_sha256") if isinstance(inputs, dict) else None
    return protocol.VerifiedPlotSource(
        {**fingerprint, "sha256": full["sha256"]}, identity["run_id"], resolved,
        files[path.with_name(f"regional_resistance_{match[1]}.csv")], digests.row_lengths,
    )


def standalone_run_id(path: Path) -> int | None:
    """Verify the native inputs once for a snapshot without a plotting stage."""
    source = _standalone_source(path.resolve(), {})
    return source.run_id if source is not None else None


def activity_input_identity(csv_path: Path | None) -> str | None:
    """Reuse the CLI's verification, or check the CSV for direct Python calls."""
    source = protocol.verified_plot_source.get()
    if source is None and csv_path is not None:
        source = _standalone_source(Path(csv_path).resolve(), {})
    return source.resolved_identity_sha256 if source is not None else None


def _verification_failure(path: Path, error: Exception) -> str:
    if isinstance(error, MemoryError):
        return f"Not enough memory to verify {path.name}. Free memory and retry the analysis."
    return f"Cannot verify {path.name}: {str(error) or type(error).__name__}. Check the input files and retry."


@contextmanager
def standalone_plot_source(path: Path, *, legacy_v1: bool = False):
    """Verify before the large CSV load and check the same files again before summarizing."""
    files = {}
    try:
        source = _standalone_source(path.resolve(), files)
    except (NativeInputError, SourceChangedError):
        raise
    except Exception as error:
        raise NativeInputError(_verification_failure(path, error)) from error
    if source is None:
        yield
        return

    if legacy_v1:
        raise NativeInputError("This CSV has a verified run manifest. Remove --legacy-v1.")

    # Reuse the verified main digest during plotting, just as the runner does.
    token = protocol.verified_plot_source.set(source)
    try:
        yield source.run_id
    except (KeyboardInterrupt, SystemExit):
        # No snapshot follows cancellation. Skip the remaining file checks
        # so a missing input cannot turn an interrupt into an ordinary error.
        files.clear()
        raise
    finally:
        protocol.verified_plot_source.reset(token)
        for file, expected in files.items():
            try:
                _check_plot_input(file, expected)
            except (NativeInputError, SourceChangedError):
                raise
            except Exception as error:
                raise SourceChangedError(_verification_failure(file, error)) from error


def _check_plot_input(file: Path, expected: dict | None) -> None:
    """Complete all source checks before the CLI can start its snapshot."""
    if expected is None:
        if file.exists():
            raise NativeInputError(f"Unexpected companion appeared during plotting: {file.name}")
        return
    metadata = {k: v for k, v in expected.items() if k != "sha256"}
    assert_source_unchanged(file, metadata)
    if "sha256" in expected:
        # Same-size edits can share a filesystem timestamp.
        previous = protocol._recheck(file)
        if (previous.digest if previous else protocol._digest(file)) != expected["sha256"]:
            raise SourceChangedError(f"Source changed while plotting: {file.name}")
        assert_source_unchanged(file, metadata)


def unavailable_plot_fields(
    columns: list[str], native: NativePlotColumns | None, *, legacy_v1: bool,
) -> frozenset[str]:
    """Limit an ambiguous preview without granting it a verified identity."""
    if native is not None:
        if legacy_v1:
            raise NativeInputError("This CSV has a verified run manifest. Remove --legacy-v1.")
        return native.unavailable
    if legacy_v1:
        return frozenset()
    # Column selection and spreadsheet exports can add, drop or reorder columns.
    unavailable = _full_schema()[1].intersection(columns)
    if not unavailable:
        return frozenset()
    logger.warning(
        "Unverified preview. Some field names were reused. Hiding fields the current model does "
        "not measure. Keep the original CSV and its run manifest together. "
        "Use --legacy-v1 only for a CSV from the earlier engine."
    )
    return unavailable


def native_plot_columns(path: Path, fingerprint: dict, columns: list[str]) -> NativePlotColumns | None:
    """Bind a chart projection to runner evidence or the matching standalone manifest."""
    verified = protocol.verified_plot_source.get()
    if verified is None:
        verified = _standalone_source(path, {})
        if verified is None:
            return None
    native = _verified_columns(path, fingerprint, columns, verified)
    warn_unmeasured_plot_fields(native.unavailable)
    return native


def warn_unmeasured_plot_fields(unavailable: frozenset[str]) -> None:
    logger.warning(
        "AMR leaves %s compatibility fields unmeasured. Plots exclude those fields, "
        "including historical drug-count bins, carriage duration, infection resolution and drug scores. "
        "Affected panels or charts may be unavailable.",
        f"{len(unavailable):,}",
    )


def verified_full_schema_digest(path: Path, fingerprint: dict, columns: list[str]) -> str | None:
    """Reuse the plot workflow's digest only for the complete verified schema."""
    verified = protocol.verified_plot_source.get()
    if verified is None:
        return None
    try:
        return _verified_columns(path, fingerprint, columns, verified).sha256
    except (OSError, ValueError, csv.Error):
        # Keep the ordinary load and its existing validation failure path.
        return None


def verified_source_digest(fingerprint: dict) -> str | None:
    """Return the active digest for these exact file attributes without rereading the CSV."""
    verified = protocol.verified_plot_source.get()
    if verified is None:
        return None
    source = verified.fingerprint
    if {key: value for key, value in source.items() if key != "sha256"} != fingerprint:
        return None
    return source["sha256"]


def snapshot_projection_digest(fingerprint: dict, previous: str | None) -> str | None:
    """A following snapshot may reuse its plot unless another source is active."""
    verified = protocol.verified_plot_source.get()
    if verified is not None and verified.fingerprint != {**fingerprint, "sha256": previous}:
        return None
    return previous


def _verified_columns(
    path: Path, fingerprint: dict, columns: list[str], verified: protocol.VerifiedPlotSource,
) -> NativePlotColumns:
    source, run_id = verified.fingerprint, verified.run_id
    if {key: value for key, value in source.items() if key != "sha256"} != fingerprint:
        raise NativeInputError("Plot source differs from the verified CSV")
    digest = source["sha256"]

    header, unavailable = _full_schema()
    if tuple(columns) != header:
        raise NativeInputError("Native plot CSV header differs from the ordered schema-18 mapping")
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        next(reader, None)
        first = next(reader, [])
    assert_source_unchanged(path, fingerprint)
    try:
        row_run_id = int(first[3])
    except (IndexError, ValueError) as error:
        raise NativeInputError("Native plot CSV has an invalid run ID") from error
    if len(first) != len(header) or first[1] != "18" or row_run_id != run_id:
        raise NativeInputError("Native plot CSV has an unexpected schema version or run ID")
    return NativePlotColumns(run_id, digest, unavailable)
