"""All-cause death associations among active infections, by home region."""

from __future__ import annotations

import numpy as np
import pandas as pd


REGIONS = (
    ("north_america", "North America"),
    ("south_america", "South America"),
    ("africa", "Africa"),
    ("asia", "Asia"),
    ("europe", "Europe"),
    ("oceania", "Oceania"),
)
TABLE_COLUMNS = ["Bacterium", *(label for _, label in REGIONS), "All regions"]
DEATH_ASSOCIATION_DESCRIPTION = (
    "All-cause death associations among people with an active infection, classified by "
    "the person's home region. Background, infection, sepsis and drug-toxicity deaths "
    "are all included. These are associations, not deaths attributed causally to the "
    "named bacterium or to resistance. A person with several active bacterial infections "
    "is counted once in every corresponding bacterium row, so rows overlap and must not "
    "be summed across bacteria. All regions is only the sum of the six mutually exclusive "
    "home-region cells within one bacterium row. Values are raw window counts divided by "
    "the exact simulated window duration and multiplied by the headline population scale."
)
_FAMILY_MARKER = "_deaths_infected_"
_CURRENTLY_INFECTED_SUFFIX = "_currently_infected"


def _integer_counts(frame: pd.DataFrame, column: str) -> np.ndarray:
    series = pd.to_numeric(frame[column], errors="coerce")
    values = series.to_numpy(dtype=float)
    too_large = series.ge(2**63).fillna(False).to_numpy(dtype=bool)
    invalid = (
        ~np.isfinite(values)
        | (values < 0)
        | (values != np.floor(values))
        | too_large
    )
    if invalid.any():
        raise ValueError(
            f"Bacterium-region death field {column} requires finite "
            "non-negative integer counts"
        )
    return series.to_numpy(dtype=np.int64)


def calculate_bacterium_region_death_counts(
    frame: pd.DataFrame,
    *,
    window_years: float,
    scale_factor: float,
) -> tuple[pd.DataFrame, str | None]:
    """Annualize one admitted baseline window's S57 association counts.

    S57 associates each all-cause death with every bacterium active above the
    native threshold immediately before death and with the person's home
    region. It does not assign causation and does not define a total across
    bacteria. Invalid values fail closed; missing or unverifiable families are
    reported as unavailable.
    """
    empty = pd.DataFrame(columns=TABLE_COLUMNS)
    if not np.isfinite(window_years) or window_years <= 0:
        raise ValueError(
            "Bacterium-region death counts require a positive finite window_years"
        )
    if not np.isfinite(scale_factor) or scale_factor <= 0:
        raise ValueError(
            "Bacterium-region death counts require a positive finite scale_factor"
        )
    if frame.empty:
        return empty, "no observations in the supplied calibration window."
    if frame.columns.duplicated().any():
        raise ValueError(
            "Bacterium-region death count input contains duplicate column names"
        )
    if not all(isinstance(column, str) for column in frame.columns):
        raise ValueError("Bacterium-region death count column names must be strings")
    if "policy_option" in frame:
        policy = pd.to_numeric(frame["policy_option"], errors="coerce")
        if not policy.eq(0).all():
            raise ValueError(
                "Bacterium-region death count input must contain only baseline "
                "policy 0 rows"
            )
    if "time_step" in frame:
        steps = pd.to_numeric(frame["time_step"], errors="coerce").to_numpy(
            dtype=float
        )
        if (
            not np.isfinite(steps).all()
            or (steps < 0).any()
            or (steps != np.floor(steps)).any()
        ):
            raise ValueError(
                "Bacterium-region death count time_step values must be finite "
                "non-negative integer days"
            )
        if len(np.unique(steps)) != len(steps):
            raise ValueError(
                "Bacterium-region death count input contains duplicate time_step rows"
            )
        if not np.equal(np.diff(np.sort(steps)), 1).all():
            raise ValueError(
                "Bacterium-region death count time_step rows must form a "
                "contiguous daily window"
            )

    region_keys = {region for region, _ in REGIONS}
    family_columns = {
        column
        for column in frame
        if _FAMILY_MARKER in column
        and not column.startswith(f"total{_FAMILY_MARKER}")
    }
    if not family_columns:
        return (
            empty,
            "per-bacterium deaths_infected_<region> fields are absent from this "
            "summary.",
        )
    if any(
        not column.split(_FAMILY_MARKER, 1)[0]
        or column.split(_FAMILY_MARKER, 1)[1] not in region_keys
        for column in family_columns
    ):
        raise ValueError(
            "Bacterium-region death field names contain an unknown home region "
            "or missing bacterium"
        )

    bacteria = {
        column.split(_FAMILY_MARKER, 1)[0] for column in family_columns
    }
    bacteria.update(
        column[: -len(_CURRENTLY_INFECTED_SUFFIX)]
        for column in frame
        if column.endswith(_CURRENTLY_INFECTED_SUFFIX)
        and column != f"total{_CURRENTLY_INFECTED_SUFFIX}"
    )
    required = [
        f"{bacterium}{_FAMILY_MARKER}{region}"
        for bacterium in sorted(bacteria)
        for region, _ in REGIONS
    ]
    missing = [column for column in required if column not in family_columns]
    if missing:
        return (
            empty,
            f"required bacterium-region death fields are missing ({len(missing)}): "
            f"{', '.join(missing[:3])}.",
        )

    numeric = {
        column: _integer_counts(frame, column) for column in sorted(family_columns)
    }
    global_deaths = (
        _integer_counts(frame, "total_deaths")
        if "total_deaths" in frame
        else None
    )
    if not any(values.any() for values in numeric.values()):
        observed_core = any(
            _integer_counts(frame, f"{bacterium}{_CURRENTLY_INFECTED_SUFFIX}").any()
            for bacterium in sorted(bacteria)
            if f"{bacterium}{_CURRENTLY_INFECTED_SUFFIX}" in frame
        )
        if not observed_core:
            return (
                empty,
                "all death-association counts are zero and per-bacterium collection "
                "cannot be verified from active-infection counts.",
            )

    rows = []
    for bacterium in sorted(bacteria):
        values = np.column_stack(
            [
                numeric[f"{bacterium}{_FAMILY_MARKER}{region}"]
                for region, _ in REGIONS
            ]
        )
        if (
            global_deaths is not None
            and (values.sum(axis=1, dtype=object) > global_deaths).any()
        ):
            raise ValueError(
                f"Death associations for {bacterium} exceed total_deaths "
                "across mutually exclusive home regions"
            )
        totals = [int(value) for value in values.sum(axis=0, dtype=object)]
        scaled = np.asarray(
            [value / window_years * scale_factor for value in [*totals, sum(totals)]],
            dtype=float,
        )
        if not np.isfinite(scaled).all():
            raise ValueError(
                f"Scaled death associations for {bacterium} are not finite"
            )
        rows.append([bacterium, *scaled])
    return pd.DataFrame(rows, columns=TABLE_COLUMNS), None
