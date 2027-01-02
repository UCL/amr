"""Headline-scope death partitions from verified Full CSV rows or a versioned companion."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
from pathlib import Path
import re
from typing import Iterable, Optional

import numpy as np
import pandas as pd

from .run_identity import extract_run_artifact_id


SCOPED_DEATH_SCHEMA = "amr.v3-scoped-infection-deaths.v1"
FULL_DEATH_SCHEMA = "V3 Full schema 18"
REGIONS = (
    ("north_america", "North America", "N. America"),
    ("south_america", "South America", "S. America"),
    ("africa", "Africa", "Africa"),
    ("asia", "Asia", "Asia"),
    ("europe", "Europe", "Europe"),
    ("oceania", "Oceania", "Oceania"),
)
AGE_GROUPS = (
    ("0_5", "0-5", "0-5yr"),
    ("6_14", "6-14", "6-14yr"),
    ("15_49", "15-49", "15-49yr"),
    ("50_79", "50-79", "50-79yr"),
    ("80plus", "80+", "80+yr"),
)
CAUSES = ("sepsis", "infection_non_sepsis")
GLOBAL_FULL_COLUMNS = {
    "sepsis": "deaths_sepsis_model_scope",
    "infection_non_sepsis": "deaths_infection_non_sepsis_model_scope",
}
COUNT_COLUMNS = ("Simulated deaths (window)", "Annual deaths (scaled)")


@dataclass
class ScopedDeathTables:
    age_table: pd.DataFrame
    region_table: pd.DataFrame
    age_region_rates: pd.DataFrame
    unavailable: Optional[str]
    schema_version: Optional[str] = None
    source_commit: Optional[str] = None
    binary_sha256: Optional[str] = None
    artifact_id: Optional[str] = None
    numeric_run_id: Optional[int] = None
    observation_window: Optional[str] = None
    sidecar_sha256: Optional[str] = None
    full_sha256: Optional[str] = None


def scoped_death_sidecar_path(simulation_csv_path: Path) -> Optional[Path]:
    artifact_id = extract_run_artifact_id(simulation_csv_path)
    if artifact_id is None:
        return None
    return simulation_csv_path.with_name(f"scoped_deaths_{artifact_id}.csv")


def _expected_columns() -> set[str]:
    columns = {
        "schema_version",
        "source_commit",
        "binary_sha256",
        "artifact_id",
        "time_step",
        "run_id",
        "repeat_id",
        "policy_option",
        "scoped_deaths_collected",
    }
    columns.update(f"scoped_deaths_{cause}_total" for cause in CAUSES)
    columns.update(
        f"scoped_deaths_{region}_{cause}"
        for region, _, _ in REGIONS
        for cause in CAUSES
    )
    columns.update(
        f"scoped_deaths_age_{age}_{cause}"
        for age, _, _ in AGE_GROUPS
        for cause in CAUSES
    )
    columns.update(
        f"scoped_deaths_{region}_age_{age}_{cause}"
        for region, _, _ in REGIONS
        for age, _, _ in AGE_GROUPS
        for cause in CAUSES
    )
    return columns


def _artifact_repeat_id(artifact_id: str) -> int:
    match = re.fullmatch(r"[0-9]{6,7}(?:_repeat_([1-9][0-9]*))?", artifact_id)
    if match is None:
        raise ValueError("Scoped-death Full artifact identity is malformed")
    return int(match.group(1) or 0)


def _integer_frame(frame: pd.DataFrame, columns: list[str], label: str) -> pd.DataFrame:
    numeric = frame[columns].apply(pd.to_numeric, errors="coerce")
    values = numeric.to_numpy(dtype=float)
    if (
        not np.isfinite(values).all()
        or (values < 0).any()
        or (values != np.floor(values)).any()
        or (values >= 2**63).any()
    ):
        raise ValueError(f"{label} must contain finite non-negative integer counts below 2^63")
    return numeric.astype("int64")


def load_scoped_death_observations(
    simulation_csv_path: Optional[Path],
    full_df: pd.DataFrame,
    selected_time_steps: Iterable[int],
    *,
    loaded_source: Optional[dict],
) -> tuple[Optional[pd.DataFrame], Optional[str]]:
    """Use S91 only for the same verified native Full file that supplied the snapshot."""
    from . import node_analysis_protocol as protocol
    from . import plot_provenance as provenance
    from .cache_provenance import assert_source_unchanged

    path = Path(simulation_csv_path).resolve() if simulation_csv_path is not None else None
    match = protocol.CSV_NAME.fullmatch(path.name) if path is not None else None
    manifest_path = path.with_name(f"run_manifest_{match[1]}.json") if match else None
    if manifest_path is None or not manifest_path.exists():
        # Preserve the independent, versioned companion route for older downloads.
        # It never derives a partition from unverified summary cells.
        return load_scoped_death_sidecar(simulation_csv_path, full_df, selected_time_steps)

    files = {}
    verified = provenance._standalone_source(path, files)
    if verified is None or not loaded_source:
        return None, "Full input lacks verified native provenance"
    manifest = protocol._read_json(manifest_path)
    assert_source_unchanged(manifest_path, files[manifest_path])
    with path.open(encoding="utf-8", newline="") as stream:
        columns = next(csv.reader(stream), [])
    native = provenance._verified_columns(path, loaded_source, columns, verified)
    provenance.check_run_rows(full_df, native.run_id)
    source = manifest.get("source_commit")
    binary = manifest.get("binary_sha256")
    if (
        not isinstance(source, str) or not re.fullmatch(r"[0-9a-f]{40}", source)
        or not isinstance(binary, str) or not re.fullmatch(r"[0-9a-f]{64}", binary)
    ):
        return None, "native Full source commit or executable identity is unavailable"
    run = manifest.get("run")
    outcome = manifest.get("outcome")
    rows = manifest["outputs"]["full"].get("rows")
    if (
        not isinstance(run, dict) or not isinstance(outcome, dict)
        or type(run.get("passes")) is not int or run["passes"] < 1
        or type(outcome.get("completed_passes")) is not int
        or outcome["completed_passes"] != run["passes"]
        or type(rows) is not int or rows != len(full_df)
    ):
        raise ValueError("Full death reporting requires a completed native run with matching rows")

    cells = {
        f"{region}_prop_age_{age}_deaths_{cause}": f"scoped_deaths_{region}_age_{age}_{cause}"
        for region, _, _ in REGIONS for age, _, _ in AGE_GROUPS for cause in CAUSES
    }
    regions = [f"{region}_deaths_{cause}" for region, _, _ in REGIONS for cause in CAUSES]
    for name in ("time_step", "regional_resistance_collected", *GLOBAL_FULL_COLUMNS.values(), *regions, *cells):
        values = full_df.get(name)
        if (
            not isinstance(values, pd.Series) or not pd.api.types.is_integer_dtype(values.dtype)
            or values.isna().any() or (values < 0).any()
        ):
            raise ValueError(f"Native Full death reporting requires nonnegative integers in {name}")
    if not full_df["regional_resistance_collected"].eq(1).all():
        raise ValueError("Native Full regional collection is incomplete")
    steps = full_df["time_step"]
    if steps.duplicated().any() or not steps.is_monotonic_increasing:
        raise ValueError("Native Full death observations must have unique increasing time steps")

    # Reconcile on every day, including days outside the requested reporting window.
    # Bound the final int64 reductions and avoid overflow while checking the inputs.
    if sum(sum(map(int, full_df[name])) for name in GLOBAL_FULL_COLUMNS.values()) >= 2**63:
        raise ValueError("Native infection deaths exceed the report's integer range")
    for cause, headline in GLOBAL_FULL_COLUMNS.items():
        regional = []
        for region, _, _ in REGIONS:
            age_cells = [f"{region}_prop_age_{age}_deaths_{cause}" for age, _, _ in AGE_GROUPS]
            actual = full_df[age_cells].to_numpy(dtype=object).sum(axis=1)
            expected = full_df[f"{region}_deaths_{cause}"].to_numpy(dtype=object)
            if not np.array_equal(actual, expected):
                raise ValueError(f"Native S91 and S90 disagree for {region} {cause}")
            regional.append(expected)
        if not np.array_equal(sum(regional), full_df[headline].to_numpy(dtype=object)):
            raise ValueError(f"Native S90 and S98 disagree for {cause}")

    selected = list(selected_time_steps)
    observations = full_df.loc[steps.isin(selected), ["time_step", *cells]].rename(columns=cells)
    if observations["time_step"].tolist() != selected:
        raise ValueError("Native death observations do not cover the selected time steps")
    observations.attrs = {
        "schema_version": FULL_DEATH_SCHEMA, "source_commit": source, "binary_sha256": binary,
        "artifact_id": match[1], "numeric_run_id": native.run_id, "full_sha256": native.sha256,
    }
    companion = scoped_death_sidecar_path(path)
    if files[companion] is not None:
        sidecar, reason = load_scoped_death_sidecar(path, full_df, selected, exact_full=True)
        if sidecar is None:
            raise ValueError(f"Verified scoped-death companion became unavailable: {reason}")
        digest = files[companion]["sha256"]
        if (sidecar.attrs["sidecar_sha256"] != digest or sidecar.attrs["source_commit"] != source
                or sidecar.attrs["binary_sha256"] != binary):
            raise ValueError("Scoped-death companion and native Full identities disagree")
        observations.attrs["sidecar_sha256"] = digest
        expected = {k: v for k, v in files[companion].items() if k != "sha256"}
        assert_source_unchanged(companion, expected)
    elif companion.exists():
        raise ValueError("Unverified scoped-death companion appeared during reporting")
    assert_source_unchanged(path, loaded_source)
    assert_source_unchanged(manifest_path, files[manifest_path])
    return observations, None


def load_scoped_death_sidecar(
    simulation_csv_path: Optional[Path],
    full_df: pd.DataFrame,
    selected_time_steps: Iterable[int],
    *,
    chunk_size: int = 512,
    exact_full: bool = False,
) -> tuple[Optional[pd.DataFrame], Optional[str]]:
    """Validate the companion and require exact cell agreement for verified native output."""

    if simulation_csv_path is None:
        return None, "compatible Full artifact path is unknown"
    simulation_csv_path = Path(simulation_csv_path)
    artifact_id = extract_run_artifact_id(simulation_csv_path)
    sidecar_path = scoped_death_sidecar_path(simulation_csv_path)
    if artifact_id is None or sidecar_path is None:
        return None, "selected Full artifact has no valid run/repeat identity"
    if not sidecar_path.exists():
        return None, f"scoped-death sidecar is absent ({sidecar_path.name})"
    sidecar_match = re.fullmatch(
        r"scoped_deaths_([0-9]{6,7}(?:_repeat_[1-9][0-9]*)?)",
        sidecar_path.stem,
    )
    if sidecar_match is None or sidecar_match.group(1) != artifact_id:
        raise ValueError("Scoped-death sidecar run/repeat artifact identity mismatch")

    expected_columns = _expected_columns()
    header = pd.read_csv(sidecar_path, nrows=0)
    header_columns = set(header.columns)
    missing = sorted(expected_columns - header_columns)
    extra = sorted(header_columns - expected_columns)
    if missing or extra:
        raise ValueError(
            "Scoped-death sidecar axes are incomplete "
            f"(missing={len(missing)}, extra={len(extra)})"
        )

    required_full = {"time_step", "run_id", *GLOBAL_FULL_COLUMNS.values()}
    broad_columns = {
        f"{region}_prop_age_{age}_deaths_{cause}"
        for region, _, _ in REGIONS
        for age, _, _ in AGE_GROUPS
        for cause in CAUSES
    }
    missing_full = sorted((required_full | broad_columns) - set(full_df.columns))
    if missing_full:
        raise ValueError(
            "Selected Full artifact lacks fields required for scoped-death "
            f"reconciliation: {missing_full}"
        )
    if "policy_option" in full_df:
        policies = pd.to_numeric(full_df["policy_option"], errors="coerce")
        if not policies.eq(0).all():
            raise ValueError("Scoped-death reporting requires baseline policy_option=0 rows")

    full_steps = pd.to_numeric(full_df["time_step"], errors="raise")
    if (
        not np.isfinite(full_steps).all()
        or not full_steps.eq(np.floor(full_steps)).all()
        or full_steps.duplicated().any()
        or not full_steps.is_monotonic_increasing
    ):
        raise ValueError("Selected Full time_step rows must be unique increasing integers")
    full_steps = full_steps.astype("int64").reset_index(drop=True)
    full_run_ids = pd.to_numeric(full_df["run_id"], errors="coerce")
    if (
        not np.isfinite(full_run_ids).all()
        or not full_run_ids.eq(np.floor(full_run_ids)).all()
        or full_run_ids.nunique() != 1
    ):
        raise ValueError("Selected Full artifact must have one finite integer run_id")
    expected_run_id = int(full_run_ids.iloc[0])
    expected_repeat_id = _artifact_repeat_id(artifact_id)

    full_globals = {
        cause: _integer_frame(
            full_df,
            [column],
            f"Full {column}",
        )[column].reset_index(drop=True)
        for cause, column in GLOBAL_FULL_COLUMNS.items()
    }
    full_broad = _integer_frame(full_df, sorted(broad_columns), "Full broad death plane")
    selected_steps = {int(step) for step in selected_time_steps}
    retained: list[pd.DataFrame] = []
    offset = 0
    previous_step: Optional[int] = None
    source_commit: Optional[str] = None
    binary_sha256: Optional[str] = None
    peak_chunk_rows = 0

    identity_text = {key: str for key in ("source_commit", "binary_sha256", "artifact_id")}
    reader = pd.read_csv(sidecar_path, chunksize=chunk_size, dtype=str if exact_full else identity_text)
    try:
        for chunk in reader:
            peak_chunk_rows = max(peak_chunk_rows, len(chunk))
            if exact_full:
                numeric_fields = expected_columns - {"schema_version", *identity_text}
                for name in numeric_fields:
                    if not chunk[name].str.fullmatch(r"[0-9]{1,20}", na=False).all():
                        raise ValueError(f"Invalid native scoped-death integer in {name}")
            if set(chunk["schema_version"].astype(str)) != {SCOPED_DEATH_SCHEMA}:
                raise ValueError("Scoped-death sidecar schema version mismatch")
            sources = set(chunk["source_commit"].astype(str))
            binaries = set(chunk["binary_sha256"].astype(str))
            artifact_ids = set(chunk["artifact_id"].astype(str))
            if len(sources) != 1 or not re.fullmatch(r"[0-9a-f]{40}", next(iter(sources))):
                raise ValueError("Scoped-death source commit identity is invalid or mixed")
            if len(binaries) != 1 or not re.fullmatch(r"[0-9a-f]{64}", next(iter(binaries))):
                raise ValueError("Scoped-death executable SHA-256 identity is invalid or mixed")
            if artifact_ids != {artifact_id}:
                raise ValueError("Scoped-death artifact_id does not match its filename identity")
            chunk_source = next(iter(sources))
            chunk_binary = next(iter(binaries))
            if source_commit is not None and chunk_source != source_commit:
                raise ValueError("Scoped-death source commit changes between chunks")
            if binary_sha256 is not None and chunk_binary != binary_sha256:
                raise ValueError("Scoped-death executable identity changes between chunks")
            source_commit, binary_sha256 = chunk_source, chunk_binary
            marker = pd.to_numeric(chunk["scoped_deaths_collected"], errors="coerce")
            if not marker.eq(1).all():
                raise ValueError("Scoped-death collection marker must be 1 on every row")
            policies = pd.to_numeric(chunk["policy_option"], errors="coerce")
            if not policies.eq(0).all():
                raise ValueError("Scoped-death policy_option must be baseline policy 0")
            side_steps = pd.to_numeric(chunk["time_step"], errors="coerce")
            if (
                not np.isfinite(side_steps).all()
                or not side_steps.eq(np.floor(side_steps)).all()
                or side_steps.duplicated().any()
                or not side_steps.is_monotonic_increasing
            ):
                raise ValueError("Scoped-death time_step rows must be unique increasing integers")
            side_steps = side_steps.astype("int64")
            if previous_step is not None and not side_steps.empty and int(side_steps.iloc[0]) <= previous_step:
                raise ValueError("Scoped-death time_step rows must be unique increasing integers")
            if not side_steps.empty:
                previous_step = int(side_steps.iloc[-1])
            expected_steps = full_steps.iloc[offset : offset + len(chunk)]
            if side_steps.tolist() != expected_steps.tolist():
                raise ValueError("Scoped-death time rows do not match selected Full artifact")
            if not pd.to_numeric(chunk["run_id"], errors="coerce").eq(expected_run_id).all():
                raise ValueError("Scoped-death run_id does not match selected Full artifact")
            if not pd.to_numeric(chunk["repeat_id"], errors="coerce").eq(expected_repeat_id).all():
                raise ValueError("Scoped-death repeat_id does not match selected Full artifact")

            count_columns = sorted(expected_columns - {
                "schema_version", "source_commit", "binary_sha256", "artifact_id", "time_step",
                "run_id", "repeat_id", "policy_option", "scoped_deaths_collected",
            })
            numeric = _integer_frame(chunk, count_columns, "Scoped-death sidecar")
            for cause in CAUSES:
                cell_columns = [
                    f"scoped_deaths_{region}_age_{age}_{cause}"
                    for region, _, _ in REGIONS
                    for age, _, _ in AGE_GROUPS
                ]
                cells = numeric[cell_columns].to_numpy(dtype=np.int64).reshape(len(chunk), 6, 5)
                global_values = numeric[f"scoped_deaths_{cause}_total"].to_numpy(dtype=np.int64)
                region_values = numeric[[
                    f"scoped_deaths_{region}_{cause}" for region, _, _ in REGIONS
                ]].to_numpy(dtype=np.int64)
                age_values = numeric[[
                    f"scoped_deaths_age_{age}_{cause}" for age, _, _ in AGE_GROUPS
                ]].to_numpy(dtype=np.int64)
                if not np.array_equal(cells.sum(axis=2), region_values):
                    raise ValueError(f"Scoped-death regional {cause} marginals do not reconcile")
                if not np.array_equal(cells.sum(axis=1), age_values):
                    raise ValueError(f"Scoped-death age {cause} marginals do not reconcile")
                if not np.array_equal(cells.sum(axis=(1, 2)), global_values):
                    raise ValueError(f"Scoped-death global {cause} marginal does not reconcile")
                expected_global = full_globals[cause].iloc[offset : offset + len(chunk)].to_numpy()
                if not np.array_equal(global_values, expected_global):
                    raise ValueError(
                        f"Scoped-death {cause} counts do not reconcile with authoritative S98"
                    )
                broad = np.column_stack([
                    full_broad[f"{region}_prop_age_{age}_deaths_{cause}"].iloc[
                        offset : offset + len(chunk)
                    ].to_numpy()
                    for region, _, _ in REGIONS
                    for age, _, _ in AGE_GROUPS
                ]).reshape(len(chunk), 6, 5)
                if exact_full and not np.array_equal(cells, broad):
                    raise ValueError(f"Scoped-death {cause} cells disagree with native S91")
                if (cells > broad).any():
                    raise ValueError(
                        f"Scoped-death {cause} cell exceeds its broad S91 counterpart"
                    )
            selected = chunk.loc[side_steps.isin(selected_steps)].copy()
            if not selected.empty:
                retained.append(selected)
            offset += len(chunk)
    finally:
        reader.close()

    if offset == 0:
        raise ValueError("Scoped-death sidecar has no observation rows")
    if offset != len(full_steps):
        raise ValueError("Scoped-death time rows do not match selected Full artifact")
    frame = pd.concat(retained, ignore_index=True) if retained else pd.DataFrame(columns=header.columns)
    digest = hashlib.sha256()
    with sidecar_path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    frame.attrs.update({
        "schema_version": SCOPED_DEATH_SCHEMA,
        "source_commit": source_commit,
        "binary_sha256": binary_sha256,
        "artifact_id": artifact_id,
        "numeric_run_id": expected_run_id,
        "path": str(sidecar_path),
        "sidecar_sha256": digest.hexdigest(),
        "peak_chunk_rows": peak_chunk_rows,
    })
    return frame, None


def calculate_scoped_death_tables(
    sidecar: Optional[pd.DataFrame],
    year_df: pd.DataFrame,
    *,
    window_years: float,
    scale_factor: float,
    observation_window: str,
    unavailable: Optional[str] = None,
) -> ScopedDeathTables:
    empty_age = pd.DataFrame(columns=["Age Group", *COUNT_COLUMNS])
    empty_region = pd.DataFrame(columns=["Region", *COUNT_COLUMNS])
    empty_rates = pd.DataFrame(columns=["Age Group", *(rate for _, _, rate in REGIONS)])
    if unavailable:
        return ScopedDeathTables(empty_age, empty_region, empty_rates, unavailable)
    if sidecar is None or sidecar.empty:
        return ScopedDeathTables(
            empty_age,
            empty_region,
            empty_rates,
            "no scoped-death observations in the calibration window",
        )
    if not np.isfinite(window_years) or window_years <= 0:
        raise ValueError("Scoped-death tables require a positive finite window_years")
    if not np.isfinite(scale_factor) or scale_factor <= 0:
        raise ValueError("Scoped-death tables require a positive finite scale_factor")
    side_steps = pd.to_numeric(sidecar["time_step"], errors="raise").astype("int64")
    year_steps = pd.to_numeric(year_df["time_step"], errors="raise").astype("int64")
    if side_steps.tolist() != year_steps.tolist():
        raise ValueError("Scoped-death calibration rows do not match the admitted Full window")

    cells = np.zeros((len(sidecar), 6, 5, 2), dtype=np.int64)
    for region_index, (region, _, _) in enumerate(REGIONS):
        for age_index, (age, _, _) in enumerate(AGE_GROUPS):
            for cause_index, cause in enumerate(CAUSES):
                cells[:, region_index, age_index, cause_index] = pd.to_numeric(
                    sidecar[f"scoped_deaths_{region}_age_{age}_{cause}"],
                    errors="raise",
                ).to_numpy(dtype=np.int64)

    def count_table(dimension: str, labels: list[str], counts: np.ndarray) -> pd.DataFrame:
        raw = [int(value) for value in counts]
        raw.append(sum(raw))
        return pd.DataFrame({
            dimension: [*labels, "Total"],
            COUNT_COLUMNS[0]: raw,
            COUNT_COLUMNS[1]: [value / window_years * scale_factor for value in raw],
        })

    region_counts = cells.sum(axis=(0, 2, 3))
    age_counts = cells.sum(axis=(0, 1, 3))
    region_table = count_table("Region", [label for _, label, _ in REGIONS], region_counts)
    age_table = count_table("Age Group", [label for _, label, _ in AGE_GROUPS], age_counts)

    rate_rows: list[dict[str, object]] = []
    cell_counts = cells.sum(axis=(0, 3))
    for age_index, (age, _, age_label) in enumerate(AGE_GROUPS):
        row: dict[str, object] = {"Age Group": age_label}
        for region_index, (region, _, region_label) in enumerate(REGIONS):
            population_column = f"{region}_population"
            share_column = f"{region}_prop_age_{age}"
            if population_column not in year_df or share_column not in year_df:
                row[region_label] = np.nan
                continue
            population = pd.to_numeric(year_df[population_column], errors="coerce")
            share = pd.to_numeric(year_df[share_column], errors="coerce")
            if (
                population.isna().any()
                or share.isna().any()
                or not np.isfinite(population).all()
                or not np.isfinite(share).all()
                or not population.ge(0).all()
                or not share.between(0, 1).all()
            ):
                row[region_label] = np.nan
                continue
            person_years = float((population * share).sum()) / 365.0
            row[region_label] = (
                float(cell_counts[region_index, age_index]) / person_years * 100_000.0
                if person_years > 0 and np.isfinite(person_years)
                else np.nan
            )
        rate_rows.append(row)

    return ScopedDeathTables(
        age_table=age_table,
        region_table=region_table,
        age_region_rates=pd.DataFrame(
            rate_rows,
            columns=["Age Group", *(label for _, _, label in REGIONS)],
        ),
        unavailable=None,
        schema_version=str(sidecar.attrs.get("schema_version")),
        source_commit=str(sidecar.attrs.get("source_commit")),
        binary_sha256=str(sidecar.attrs.get("binary_sha256")),
        artifact_id=str(sidecar.attrs.get("artifact_id")),
        numeric_run_id=int(sidecar.attrs["numeric_run_id"]),
        observation_window=observation_window,
        sidecar_sha256=sidecar.attrs.get("sidecar_sha256"),
        full_sha256=sidecar.attrs.get("full_sha256"),
    )
