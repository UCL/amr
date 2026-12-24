"""Versioned display-only calibration target range registry."""

from __future__ import annotations

import argparse
import math
from datetime import date
from pathlib import Path
from typing import BinaryIO, Mapping

import pandas as pd


VERSION = "calibration-target-ranges-v1"
TARGET_YEAR = 2025
FIELDNAMES = [
    "target_set_version", "target_family", "target_key", "target_label",
    "target_year", "central_value", "plausible_lower", "plausible_upper",
    "unit", "interval_kind", "provenance_class", "source_id",
    "source_url_or_doi", "range_method", "rationale", "last_reviewed",
]
FAMILIES = {"headline", "drug_class_share", "infection_incidence", "carriage", "infection_deaths"}
UNITS = {"millions", "percent", "proportion"}
INTERVAL_KINDS = {"published_uncertainty_range", "derived_plausible_range", "expert_plausible_range", "design_constraint"}
PROVENANCE_CLASSES = {"published_source_range", "source_informed_transformed", "expert_best_guess_placeholder", "structural_design"}


def normalize_target_key(value: object) -> str:
    key = " ".join(str(value).strip().casefold().split())
    return key[:-2].rstrip() if key.endswith(" *") else key


def load_reference_ranges(references) -> pd.DataFrame:
    """Bind all display ranges to the points in the same verified report inputs."""
    targets = references.targets
    year = targets["target_year"]
    expected = {
        ("headline", metric["key"], year): (metric["target"], metric["unit"])
        for metric in targets["headline_metrics"]
    }
    burden = targets["bacteria_burden_targets"]
    for family, reference, key, value, unit in (
        ("infection_incidence", burden["infection_incidence_path"], "Bacteria", "annual_infection_proportion", "proportion"),
        ("infection_deaths", burden["deaths_by_bacteria_path"], "Bacteria", "annual_deaths_millions", "millions"),
        ("carriage", burden["microbiome_carriage_path"], "Bacteria", "carriage_proportion", "proportion"),
        ("drug_class_share", targets["drug_class_targets"]["history"]["share_path"], "Class", f"Share_{year} (%)", "percent"),
    ):
        frame = pd.read_csv(references.csv(references.path(reference).name))
        for name, point in zip(frame[key], frame[value]):
            expected[family, name, year] = (float(point), unit)
    ranges = references.path(targets["target_uncertainty"]["path"])
    return load_target_ranges(references.csv(ranges.name), expected_year=year, expected_points=expected)


def load_target_ranges(
    path: Path | BinaryIO,
    *,
    expected_year: int,
    expected_points: Mapping[tuple[str, str, int], tuple[float, str]] | None = None,
) -> pd.DataFrame:
    """Load and fail-closed validate a v1 display-only registry."""
    if expected_year != TARGET_YEAR:
        raise ValueError(f"{VERSION} supports target_year={TARGET_YEAR} only")
    frame = pd.read_csv(path, keep_default_na=False)
    if list(frame.columns) != FIELDNAMES:
        raise ValueError("Target-range registry columns do not match v1 schema")
    if frame.empty:
        raise ValueError("Target-range registry is empty")
    if set(frame["target_set_version"].astype(str)) != {VERSION}:
        raise ValueError(f"Target-range registry requires version {VERSION}")
    if not set(frame["target_family"].astype(str)).issubset(FAMILIES):
        raise ValueError("Target-range registry has unknown target_family")
    if not set(frame["unit"].astype(str)).issubset(UNITS):
        raise ValueError("Target-range registry has unknown unit")
    if not set(frame["interval_kind"].astype(str)).issubset(INTERVAL_KINDS):
        raise ValueError("Target-range registry has unknown interval_kind")
    if not set(frame["provenance_class"].astype(str)).issubset(PROVENANCE_CLASSES):
        raise ValueError("Target-range registry has unknown provenance_class")
    years = pd.to_numeric(frame["target_year"], errors="raise")
    if not years.eq(expected_year).all() or not years.eq(years.astype(int)).all():
        raise ValueError("Target-range registry target_year mismatch")
    for column in ("central_value", "plausible_lower", "plausible_upper"):
        values = pd.to_numeric(frame[column], errors="raise")
        if not values.map(math.isfinite).all() or values.lt(0).any():
            raise ValueError(f"Target-range registry {column} must be finite and non-negative")
        frame[column] = values.astype(float)
    if not (frame["plausible_lower"] <= frame["central_value"]).all() or not (
        frame["central_value"] <= frame["plausible_upper"]
    ).all():
        raise ValueError("Target-range bounds must contain the central value")
    if frame.loc[frame["unit"].eq("proportion"), "plausible_upper"].gt(1).any():
        raise ValueError("Proportion target ranges cannot exceed 1")
    if frame.loc[frame["unit"].eq("percent"), "plausible_upper"].gt(100).any():
        raise ValueError("Percent target ranges cannot exceed 100")
    required_text = ["target_key", "target_label", "source_id", "range_method", "rationale", "last_reviewed"]
    for column in required_text:
        if frame[column].isna().any() or frame[column].astype(str).str.strip().eq("").any():
            raise ValueError(f"Target-range registry requires nonblank {column}")
    for value in frame["last_reviewed"].astype(str):
        try:
            date.fromisoformat(value)
        except ValueError as error:
            raise ValueError("Target-range registry last_reviewed must be ISO dates") from error
    if frame["source_url_or_doi"].map(lambda value: not isinstance(value, str)).any():
        raise ValueError("Target-range source_url_or_doi must be a string")
    published = frame["interval_kind"].eq("published_uncertainty_range")
    if frame.loc[published, "source_url_or_doi"].str.strip().eq("").any():
        raise ValueError("Published uncertainty ranges require a source URL or DOI")
    semantic_keys = [
        (str(row.target_set_version), str(row.target_family), normalize_target_key(row.target_key), int(row.target_year))
        for row in frame.itertuples()
    ]
    if len(semantic_keys) != len(set(semantic_keys)):
        raise ValueError("Target-range registry has duplicate semantic keys")
    if expected_points is not None:
        normalized_expected = {
            (family, normalize_target_key(key), year): value
            for (family, key, year), value in expected_points.items()
        }
        actual_keys = {
            (str(row.target_family), normalize_target_key(row.target_key), int(row.target_year))
            for row in frame.itertuples()
        }
        if actual_keys != set(normalized_expected):
            missing = set(normalized_expected) - actual_keys
            unknown = actual_keys - set(normalized_expected)
            raise ValueError(f"Target-range semantic keys differ from point targets: missing={len(missing)}, unknown={len(unknown)}")
        for row in frame.itertuples():
            key = (str(row.target_family), normalize_target_key(row.target_key), int(row.target_year))
            expected_value, expected_unit = normalized_expected[key]
            if not math.isclose(float(row.central_value), expected_value, rel_tol=0, abs_tol=1e-12):
                raise ValueError(f"Target-range central value differs from point target: {key}")
            if str(row.unit) != expected_unit:
                raise ValueError(f"Target-range unit differs from point target: {key}")
    return frame


def load_expected_points(path: Path) -> dict[tuple[str, str, int], tuple[float, str]]:
    frame = pd.read_csv(path)
    required = ["target_family", "target_key", "target_year", "central_value", "unit"]
    if list(frame.columns) != required or frame.empty:
        raise ValueError("Point-target binding file has invalid columns or is empty")
    result = {}
    for row in frame.itertuples():
        key = (str(row.target_family), str(row.target_key), int(row.target_year))
        if key in result:
            raise ValueError("Point-target binding file has duplicate semantic keys")
        value = float(row.central_value)
        if not math.isfinite(value):
            raise ValueError("Point-target central values must be finite")
        result[key] = (value, str(row.unit))
    return result


def build_registry(source: Path, output: Path, *, expected_year: int, expected_points=None) -> None:
    """Validate an explicitly supplied registry and publish normalized CSV bytes."""
    frame = load_target_ranges(source, expected_year=expected_year, expected_points=expected_points)
    output.parent.mkdir(parents=True, exist_ok=True)
    ordered = frame.assign(_normalized_key=frame["target_key"].map(normalize_target_key)).sort_values(
        ["target_family", "_normalized_key", "target_year"], kind="stable"
    ).drop(columns="_normalized_key")
    temporary = output.with_name(output.name + ".tmp")
    if temporary.exists():
        raise FileExistsError(f"Temporary output already exists: {temporary}")
    ordered.to_csv(temporary, index=False, columns=FIELDNAMES, lineterminator="\n")
    temporary.replace(output)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--target-year", type=int, choices=[TARGET_YEAR], default=TARGET_YEAR)
    parser.add_argument("--point-targets", type=Path, required=True)
    args = parser.parse_args()
    expected = load_expected_points(args.point_targets)
    build_registry(args.source, args.output, expected_year=args.target_year, expected_points=expected)


if __name__ == "__main__":
    main()
