"""Generate an AMR calibration snapshot from the configured CSV.

Run directly or use python -m amr_simulation_output_analysis.calibration_summary.
Supply --simulation-csv to select the input. Use --output-dir to select the destination.
"""

from __future__ import annotations

import argparse
import logging
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

if __name__ == "__main__" and not __package__:
    # Keep direct script execution equivalent to the package command. Import
    # through the package once so its plotting modules use the same classes.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from amr_simulation_output_analysis.calibration_summary import main

    raise SystemExit(main(sys.argv[1:]))

import numpy as np
import pandas as pd

from . import bloodstream, bone_joint, cdi, episode_pathways, sti_treatment
from .config import PlotConfig
from .report_inputs import MANIFEST_SHA256, TOPICAL_ONLY_DRUGS, ReportInputError, ReportInputs, load_report_inputs
from .data_loader import DataCache, get_csv_columns
from .plot_provenance import check_snapshot_rows, standalone_run_id
from .bacterium_region_deaths import (
    DEATH_ASSOCIATION_DESCRIPTION,
    calculate_bacterium_region_death_counts,
)
from .regional_incidence import (
    REGIONAL_INFECTION_INCIDENCE_DESCRIPTION,
    calculate_regional_infection_incidence,
    write_regional_infection_incidence,
)
from .scoped_deaths import (
    COUNT_COLUMNS,
    SCOPED_DEATH_SCHEMA,
    ScopedDeathTables,
    calculate_scoped_death_tables,
    load_scoped_death_observations,
)
from .utils import extract_simulation_run_id

REGIONAL_RESISTANCE_SCHEMA = "amr.v3-regional-resistance.v1"
REGIONAL_RESISTANCE_REGIONS = (
    ("north_america", "North America"),
    ("south_america", "South America"),
    ("africa", "Africa"),
    ("asia", "Asia"),
    ("europe", "Europe"),
    ("oceania", "Oceania"),
)
REGIONAL_CHUNK_ROWS = 2048
REGIONAL_PREVALENCE = "Infection resistance mean (%)"
REGIONAL_CONDITIONAL = "Conditional mean any_r among positives (%)"
REGIONAL_COLUMNS = ["Region", REGIONAL_PREVALENCE, "Prevalence pairs", REGIONAL_CONDITIONAL, "Conditional pairs"]

LOG_RATIO_FLOOR_VALUE = 1e-3  # floor simulation values to 0.001 units before log ratios
REPO_ROOT = Path(__file__).resolve().parents[1]

DEFAULT_CALIBRATION_SCORE_CONFIG: Dict[str, object] = {
    "enabled": True,
    "cap": 4.0,
    "report_top_contributors": 8,
    "weights": {
        "headline": 0.20,
        "drug_usage": 0.25,
        "resistance": 0.45,
        "burden": 0.05,
        "resistance_locus": 0.05,
    },
    "thresholds": {
        "strong": 1.0,
        "usable": 1.5,
    },
    "gates": {
        "people_on_antibiotics_millions": {"relative_tolerance": 0.25},
        "infection_deaths_millions": {"relative_tolerance": 0.25},
        "resistance_weighted_abs_delta_pp": {"max": 15.0},
        "infection_resistance_distance_percentile": {"percentile": 99.0, "max": 4.0},
    },
    "headline": {
        "relative_tolerance": 0.15,
        "absolute_percent_tolerance": 3.0,
        "minimum_absolute_scale": 0.1,
        "metric_overrides": {
            "infection_deaths_millions": {"relative_tolerance": 0.20, "minimum_absolute_scale": 0.25},
            "people_on_antibiotics_millions": {"relative_tolerance": 0.15, "minimum_absolute_scale": 2.0},
            "annual_infection_incidence_percent": {"absolute_tolerance": 3.0},
            "sepsis_incident_cases_millions": {"relative_tolerance": 0.20, "minimum_absolute_scale": 1.0},
        },
    },
    "drug_usage": {
        "absolute_tolerance_pp": 3.0,
    },
    "resistance": {
        "component_weights": {"infection": 4.0, "average": 1.0},
        "tolerances_pp": {"infection": 10.0, "average": 10.0},
    },
    "burden": {
        "relative_tolerance": 0.50,
        "minimum_absolute_scales": {
            "infection": 0.05,
            "carriage": 0.05,
            "deaths": 0.01,
        },
    },
}

CALIBRATION_SCORE_BLOCK_LABELS: Dict[str, str] = {
    "headline": "Headline",
    "drug_usage": "Drug usage",
    "resistance": "Infection resistance",
    "burden": "Bacteria burden consistency",
    "resistance_locus": "Resistance locus",
}

RESISTANCE_SIM_COL = "Infection resistance simulation (%)"
RESISTANCE_TARGET_COL = "Infection resistance target (%)"
RESISTANCE_INCLUDED = {
    "infection": "Infection target included in score",
    "average": "Average target included in score",
}
RESISTANCE_DELTA_COL = "Infection resistance delta (pp)"

MODEL_SCOPE_DEATH_COLUMNS = (
    "deaths_sepsis_model_scope",
    "deaths_infection_non_sepsis_model_scope",
)
SYNDROME_ACQUISITION_COLUMNS = bloodstream.EVENT_COLUMNS

DRUG_CLASS_TABLE_COLUMNS = [
    "Class",
    "Share (%)",
    "Target min (%)",
    "Target max (%)",
    "Delta vs mid (%)",
    "Estimated users (millions)",
    "Target users min (millions)",
    "Target users max (millions)",
    "Delta vs mid users",
    "Included drugs",
]

DEFAULT_DRUG_CLASS_LABEL = "Other / unspecified"
QUINOLONE_TARGET_KEY = "Quinolones/Fluoroquinolones (J01M)"
QUINOLONE_LABEL = "Quinolones (J01M)"

DRUG_SLUG_NORMALIZATION_OVERRIDES = {
    "doxyclycline": "doxycycline",
}

CROSS_RESISTANCE_CLASS_OVERRIDES: Tuple[Tuple[str, Tuple[str, ...]], ...] = (
    (
        "Penicillins (J01C)",
        (
            "penicillin_g",
            "ampicillin",
            "amoxicillin",
            "piperacillin",
            "ticarcillin",
        ),
    ),
    (
        "Beta-lactamase combinations (J01CR)",
        (
            "amoxicillin_clavulanate",
            "ampicillin_sulbactam",
            "piperacillin_tazobactam",
            "ticarcillin_clavulanate",
        ),
    ),
    (
        "Cephalosporins 1-2G",
        (
            "cephalexin",
            "cefazolin",
            "cefuroxime",
        ),
    ),
    (
        "Cephalosporins 3G",
        (
            "ceftriaxone",
            "ceftazidime",
        ),
    ),
    (
        "Cephalosporins 3G/BLI",
        (
            "ceftolozane_tazobactam",
        ),
    ),
    (
        "Cephalosporins 4G",
        (
            "cefepime",
        ),
    ),
    (
        "Anti-MRSA Cephalosporins (5G)",
        (
            "ceftaroline",
        ),
    ),
    (
        "Siderophore Cephalosporins",
        (
            "cefiderocol",
        ),
    ),
    (
        "Novel BL/BLI",
        (
            "ceftazidime_avibactam",
            "meropenem_vaborbactam",
        ),
    ),
    (
        "Monobactams",
        (
            "aztreonam",
        ),
    ),
    (
        "Carbapenems (J01DH)",
        ("meropenem", "imipenem_c", "ertapenem"),
    ),
    (
        "Macrolides (J01F)",
        ("erythromycin", "azithromycin", "clarithromycin"),
    ),
    (
        "Lincosamides (J01FF)",
        ("clindamycin",),
    ),
    (
        QUINOLONE_LABEL,
        ("ciprofloxacin", "levofloxacin", "moxifloxacin", "ofloxacin", "nalidixic_acid"),
    ),
    ("Aminoglycosides (J01G)", ("gentamicin", "tobramycin", "amikacin")),
    ("Tetracyclines (J01A)", ("tetracycline", "doxycycline", "minocycline", "tigecycline")),
    ("Sulfonamides (J01E)", ("trim_sulf", "sulfanilamide")),
    ("Glycopeptides (J01XA)", ("vancomycin", "teicoplanin")),
    ("Lipoglycopeptides", ("dalbavancin",)),
    ("Oxazolidinones (J01XX)", ("linezolid", "tedizolid")),
    ("Lipopeptides (J01XX09)", ("daptomycin",)),
    ("Polymyxins (J01XB)", ("colistin",)),
    ("Rifamycins (J04AB)", ("rifampicin",)),
    ("Chloramphenicol (J01BA)", ("chloramphenicol",)),
    ("Nitrofurans (J01XE)", ("nitrofurantoin", "furazolidone")),
    ("Fosfomycin (J01XX01)", ("fosfomycin",)),
    ("Fusidic acid (J01XC)", ("fusidic_a",)),
    ("Streptogramins (J01FG)", ("quinu_dalfo",)),
    ("Nitroimidazoles", ("metronidazole",)),
    ("Fidaxomicin", ("fidaxomicin",)),
)

def _consumption_classes(reference_classes: list[dict]) -> list[dict]:
    """Keep V1 target keys and values intact while counting eligible V3 drugs."""
    classes = []
    for entry in reference_classes:
        drugs = [drug for drug in entry["drugs"] if drug not in TOPICAL_ONLY_DRUGS]
        if entry["name"] == QUINOLONE_TARGET_KEY:
            # The frozen consumption roster predates the 62nd drug. This is
            # an exposure measurement only, with no new resistance benchmark.
            if "nalidixic_acid" not in drugs:
                drugs.append("nalidixic_acid")
            entry = {**entry, "label": QUINOLONE_LABEL}
        classes.append({**entry, "drugs": drugs})
    return classes


@dataclass
class CalibrationTargets:
    target_year: int
    headline_metrics: Iterable[Dict[str, object]]
    resistance_target_path: Path
    microbiome_resident_path: Optional[Path] = None
    infection_incidence_path: Optional[Path] = None
    microbiome_carriage_path: Optional[Path] = None
    deaths_by_bacteria_path: Optional[Path] = None
    microbiome_target: Optional[Dict[str, object]] = None
    drug_class_targets: Optional[Dict[str, object]] = None
    total_antibiotic_target: Optional[float] = None
    world_population: Optional[float] = None
    calibration_score_config: Optional[Dict[str, object]] = None
    references: Optional[ReportInputs] = None

    @classmethod
    def load(cls, root: Path) -> "CalibrationTargets":
        references = load_report_inputs(root)
        payload = references.targets
        resistance = payload["resistance_targets"]
        burden = payload["bacteria_burden_targets"]
        drug_class_config = dict(payload["drug_class_targets"])
        drug_class_config["classes"] = _consumption_classes(drug_class_config["classes"])
        drug_class_config["path"] = references.path(drug_class_config["path"])
        history = dict(drug_class_config["history"])
        history["share_path"] = references.path(history["share_path"])
        drug_class_config["history"] = history

        microbiome_target = payload.get("microbiome_resistance")
        scaling_payload = payload.get("population_scaling", {})
        world_population = None
        if isinstance(scaling_payload, dict):
            world_population = scaling_payload.get("world_population")
            if isinstance(world_population, (int, float)):
                world_population = float(world_population)
            else:
                world_population = None

        total_antibiotic_target = None
        for metric in payload.get("headline_metrics", []):
            if metric.get("key") == "people_on_antibiotics_millions":
                target_value = metric.get("target")
                if isinstance(target_value, (int, float)):
                    total_antibiotic_target = float(target_value)
                break

        score_config = _merge_nested_config(
            DEFAULT_CALIBRATION_SCORE_CONFIG,
            payload.get("calibration_score") if isinstance(payload.get("calibration_score"), dict) else None,
        )

        return cls(
            target_year=payload.get("target_year", 2025),
            headline_metrics=payload.get("headline_metrics", []),
            references=references,
            resistance_target_path=references.path(resistance["long_form_path"]),
            microbiome_resident_path=references.path(
                resistance.get("microbiome_resident_path", "data/microbiome_resistance_resident_values.csv")
            ),
            infection_incidence_path=references.path(burden["infection_incidence_path"]),
            microbiome_carriage_path=references.path(burden["microbiome_carriage_path"]),
            deaths_by_bacteria_path=references.path(burden["deaths_by_bacteria_path"]),
            microbiome_target=microbiome_target,
            drug_class_targets=drug_class_config,
            total_antibiotic_target=total_antibiotic_target,
            world_population=world_population,
            calibration_score_config=score_config,
        )


def _merge_nested_config(
    defaults: Dict[str, object],
    overrides: Optional[Dict[str, object]],
) -> Dict[str, object]:
    merged: Dict[str, object] = {}
    override_dict = overrides if isinstance(overrides, dict) else {}
    for key, value in defaults.items():
        override_value = override_dict.get(key)
        if isinstance(value, dict):
            merged[key] = _merge_nested_config(
                value,
                override_value if isinstance(override_value, dict) else None,
            )
            continue
        merged[key] = override_value if override_value is not None else value

    for key, value in override_dict.items():
        if key not in merged:
            merged[key] = value
    return merged


def _coerce_float(value: object) -> Optional[float]:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        numeric = float(value)
        return numeric if np.isfinite(numeric) else None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    return numeric if np.isfinite(numeric) else None


def _capped_distance(
    delta: Optional[float],
    scale: Optional[float],
    cap: float,
) -> Optional[float]:
    if delta is None or scale is None or scale <= 0 or not np.isfinite(scale):
        return None
    if not np.isfinite(delta):
        return None
    return float(min(abs(delta) / scale, cap))


def _relative_scale(
    target: Optional[float],
    relative_tolerance: float,
    minimum_absolute_scale: float,
) -> Optional[float]:
    if relative_tolerance <= 0:
        return None
    if target is None or not np.isfinite(target):
        return float(minimum_absolute_scale) if minimum_absolute_scale > 0 else None
    return max(abs(target) * relative_tolerance, minimum_absolute_scale)


def _range_distance(
    simulation: Optional[float],
    min_value: Optional[float],
    max_value: Optional[float],
    tolerance: float,
    cap: float,
) -> Optional[float]:
    if simulation is None or not np.isfinite(simulation) or tolerance <= 0:
        return None
    if min_value is not None and simulation < min_value:
        return _capped_distance(min_value - simulation, tolerance, cap)
    if max_value is not None and simulation > max_value:
        return _capped_distance(simulation - max_value, tolerance, cap)
    return 0.0


def _weighted_mean(values: List[Tuple[Optional[float], float]]) -> Optional[float]:
    weighted_sum = 0.0
    total_weight = 0.0
    for value, weight in values:
        if value is None or not np.isfinite(value) or weight <= 0 or not np.isfinite(weight):
            continue
        weighted_sum += value * weight
        total_weight += weight
    if total_weight <= 0:
        return None
    return weighted_sum / total_weight


def _score_label(score: Optional[float], thresholds: Dict[str, object]) -> str:
    if score is None:
        return "n/a"
    strong_threshold = _coerce_float(thresholds.get("strong"))
    usable_threshold = _coerce_float(thresholds.get("usable"))
    if strong_threshold is not None and score < strong_threshold:
        return "strong"
    if usable_threshold is not None and score <= usable_threshold:
        return "usable"
    return "weak"


def _contributor_group_key(block: object, target: object) -> str:
    block_text = str(block or "").strip()
    target_text = str(target or "").strip()
    if block_text == CALIBRATION_SCORE_BLOCK_LABELS["resistance"]:
        bacteria_name = target_text.split(" / ", 1)[0].strip()
        if bacteria_name:
            return f"resistance:{bacteria_name.lower()}"
        return "resistance:unknown"
    return f"{block_text.lower()}::{target_text.lower()}"


class CalibrationWindowError(ValueError):
    """The requested observation window cannot support a calibration result."""


class CalibrationWindowNotReached(CalibrationWindowError):
    """A continuous run ended before the last required observation."""


def _model_time_steps(frame: pd.DataFrame) -> pd.Series:
    """Return model days as exact nonnegative integers."""

    if "time_step" not in frame.columns:
        raise CalibrationWindowError(
            "Calibration requires time_step to verify its daily observation window"
        )
    steps = pd.to_numeric(frame["time_step"], errors="coerce")
    if (
        steps.isna().any()
        or not np.isfinite(steps).all()
        or not steps.eq(np.floor(steps)).all()
        or not (steps.ge(0) & steps.lt(2**63)).all()
    ):
        raise CalibrationWindowError(
            "Calibration time_step values must be finite nonnegative integer days"
        )
    return steps.astype("int64")


def _require_single_run_identity(frame: pd.DataFrame, label: str) -> None:
    """Require one explicit run identity across the admitted baseline rows."""

    if "run_id" not in frame.columns:
        raise CalibrationWindowError(f"{label} requires run_id")
    run_ids = frame["run_id"]
    if run_ids.isna().any() or run_ids.nunique(dropna=False) != 1:
        raise CalibrationWindowError(f"{label} requires one baseline run_id")


def _validate_calibration_window(
    frame: pd.DataFrame,
    target_year: int,
    *,
    simulation_start_year: int = 1930,
    window_years_before: int = 0,
    window_years_after: int = 0,
) -> float:
    """Require exactly one baseline observation for every requested model day."""

    first_year = int(target_year) - max(0, int(window_years_before))
    end_year = int(target_year) + max(0, int(window_years_after)) + 1
    first_step = (first_year - int(simulation_start_year)) * 365
    end_step = (end_year - int(simulation_start_year)) * 365
    expected_days = end_step - first_step
    label = _calibration_window_year_range(
        target_year, window_years_before, window_years_after
    )
    steps = _model_time_steps(frame)
    in_window = steps.ge(first_step) & steps.lt(end_step)
    missing_days = expected_days - steps.loc[in_window].nunique()
    duplicate_rows = len(steps) - steps.nunique()
    unexpected_days = int((~in_window).sum())
    if (
        len(frame) != expected_days
        or missing_days
        or duplicate_rows
        or unexpected_days
    ):
        raise CalibrationWindowError(
            f"Calibration window {label} requires one baseline row for each of "
            f"{expected_days} days (time_step {first_step} to {end_step - 1}); "
            f"found {len(frame)} rows, {missing_days} missing days, "
            f"{duplicate_rows} duplicate rows, and {unexpected_days} out-of-window "
            "rows. No substitute period is used."
        )
    _require_single_run_identity(frame, f"Calibration window {label}")
    return expected_days / 365.0


def _select_baseline_policy_rows(frame: pd.DataFrame) -> pd.DataFrame:
    """Exclude counterfactual policy rows from calibration admission."""

    if "policy_option" not in frame.columns:
        return frame
    policy = pd.to_numeric(frame["policy_option"], errors="coerce")
    baseline = policy.eq(0)
    if not baseline.any():
        raise CalibrationWindowError(
            "Calibration summary requires policy_option=0 baseline rows when "
            "the policy_option column is present"
        )
    return frame.loc[baseline].reset_index(drop=True)


def _regional_sidecar_path(simulation_csv_path: Path) -> Optional[Path]:
    artifact_id = extract_simulation_run_id(simulation_csv_path)
    if artifact_id is None:
        return None
    return simulation_csv_path.with_name(f"regional_resistance_{artifact_id}.csv")


def _regional_bacteria_aliases(bacteria: Iterable[str]) -> Dict[str, str]:
    """Map reference bacterium slugs to the bacterium names emitted in the CSVs.

    This is the canonical-to-raw alias of ``_calculate_resistance_table``
    (reference ``providencia_stuartii`` -> emitted ``p_stuartii``). Two
    emitted names with one reference label would make the comparison ambiguous.
    """
    aliases: Dict[str, str] = {}
    for raw in sorted(bacteria):
        canonical = _canonicalize_bacteria_slug(raw)
        if canonical in aliases:
            raise ValueError(
                "Regional resistance Full bacterium axes are ambiguous: "
                f"{aliases[canonical]} and {raw} share the reference label {canonical}"
            )
        aliases[canonical] = raw
    return aliases


def _regional_target_pairs(
    targets: pd.DataFrame,
    aliases: Dict[str, str],
    drugs: Iterable[str],
) -> Tuple[Set[Tuple[str, str]], Set[Tuple[str, str]]]:
    """Return (emitted pairs, reference pairs outside the emitted axes)."""
    drug_axis = set(drugs)
    emitted: Set[Tuple[str, str]] = set()
    outside: Set[Tuple[str, str]] = set()
    for row in targets.itertuples():
        if not getattr(row, "include_in_score", True) or pd.isna(getattr(row, "target", np.nan)):
            continue
        bacterium, drug = str(row.bacteria_slug), str(row.drug_slug)
        if drug in TOPICAL_ONLY_DRUGS:
            continue
        raw = aliases.get(bacterium)
        if raw is not None and drug in drug_axis:
            emitted.add((raw, drug))
        else:
            outside.add((bacterium, drug))
    return emitted, outside


def _validate_regional_values(
    chunk: pd.DataFrame,
    infected_columns: List[str],
    positive_limits: Dict[str, str],
    sum_limits: Dict[str, str],
) -> None:
    """Check every projected observation, including days outside the report window."""
    numeric = chunk[[*infected_columns, *positive_limits, *sum_limits]]
    other = numeric.select_dtypes(exclude="number")
    if other.shape[1]:
        # Convert through text so an inferred boolean cannot become a count
        # of zero or one, even when mixed with numbers or missing cells.
        numeric[other.columns] = other.astype(str).apply(pd.to_numeric, errors="coerce")
    values = numeric.to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Regional resistance sidecar values must be non-negative finite numbers")
    del values

    def integer_counts(columns: Iterable[str]) -> bool:
        # A single decimal token can promote a whole count column to float64.
        # At 2**53 an adjacent integer may already have rounded to this value.
        floats = numeric[list(columns)].select_dtypes(exclude="integer").to_numpy(dtype=float)
        if (floats >= 2**53).any():
            raise ValueError("Regional resistance counts parsed as floats must be below 2**53")
        return np.equal(floats, np.floor(floats)).all()

    # Keep ordinary int64 blocks in place. If an unsigned value needs all
    # 64 bits, use uint64 throughout to avoid a mixed-type float comparison.
    count_dtype = np.uint64 if numeric.select_dtypes(include="uint64").shape[1] else np.int64

    def exceeds_limit(limits: Dict[str, str], tolerance: float = 0.0) -> bool:
        observed = numeric[list(limits)]
        allowed = numeric[list(limits.values())]
        allowed.columns = observed.columns
        if tolerance:
            # Only a fractional sum can exceed its integer limit by less than
            # one. Adding the tolerance to every limit would round large counts.
            floating = observed.select_dtypes(exclude="integer")
            if (floating.to_numpy(dtype=float) >= 2**53).any():
                raise ValueError("Regional resistance sums parsed as floats must be below 2**53")
            if (floating > allowed[floating.columns] + tolerance).to_numpy().any():
                return True
            observed = observed.select_dtypes(include="integer")
            allowed = allowed[observed.columns]
        # Both sides are now validated non-negative integers.
        return (observed.to_numpy(dtype=count_dtype) > allowed.to_numpy(dtype=count_dtype)).any()

    if not integer_counts(infected_columns):
        raise ValueError("Regional resistance infected counts must be integers")
    if not integer_counts(positive_limits) or exceeds_limit(positive_limits):
        raise ValueError("Regional resistance positive counts are invalid")
    if exceeds_limit(sum_limits, tolerance=1e-9):
        raise ValueError("Regional resistance sums exceed positive counts")


@dataclass(repr=False)
class _RegionalLayout:
    """The only Full fields needed to validate a regional CSV."""

    steps: pd.Series
    run_id: int
    bacteria: list[str]
    drugs: list[str]


def _regional_layout(full_df: pd.DataFrame) -> _RegionalLayout:
    full_steps = pd.to_numeric(full_df["time_step"], errors="raise").astype("int64")
    full_run_ids = pd.to_numeric(full_df["run_id"], errors="raise")
    if full_run_ids.nunique() != 1:
        raise ValueError("Selected Full artifact must have one run_id")
    expected_run_id = int(full_run_ids.iloc[0])
    return _RegionalLayout(full_steps, expected_run_id, *_regional_axes(full_df.columns))


def _regional_axes(columns):
    """Derive the same axes from the physical Full header and selected rows."""
    bacteria = sorted(_bacteria_slugs(columns))
    drugs_by_bacterium = []
    for bacterium in bacteria:
        prefix = f"{bacterium}_infected_with_any_r_positive_"
        drugs_by_bacterium.append({
            column[len(prefix):]
            for column in columns
            if column.startswith(prefix)
            and not column[len(prefix):].startswith(("hospital_", "community_"))
        })
    drugs = sorted(drugs_by_bacterium[0]) if drugs_by_bacterium else []
    if any(candidate != set(drugs) for candidate in drugs_by_bacterium):
        raise ValueError("Regional resistance Full bacterium-drug axes are inconsistent")
    if len(bacteria) != 42 or len(drugs) != 62:
        raise ValueError(f"Regional resistance Full axes must be 42 bacteria x 62 drugs; got {len(bacteria)} x {len(drugs)}")
    return bacteria, drugs


def _regional_pairs(layout: _RegionalLayout, prevalence_targets, conditional_targets):
    bacteria, drugs = layout.bacteria, layout.drugs
    # Resolve canonical reference slugs onto the loader's validated axes.
    # Report labels outside those axes without widening the header check.
    aliases = _regional_bacteria_aliases(bacteria)
    prevalence_pairs, prevalence_outside = _regional_target_pairs(prevalence_targets, aliases, drugs)
    conditional_pairs, conditional_outside = _regional_target_pairs(conditional_targets, aliases, drugs)
    outside = prevalence_outside | conditional_outside
    if outside:
        logging.getLogger(__name__).warning(
            "%d reference pairs are outside the validated regional CSV axes "
            "and cannot contribute to the regional comparison "
            "(unsupported bacteria: %s; unsupported drugs: %s).",
            len(outside),
            ", ".join(sorted({b for b, _ in outside if b not in aliases})) or "none",
            ", ".join(sorted({d for _, d in outside if d not in drugs})) or "none",
        )
    return prevalence_pairs, conditional_pairs


def _load_regional_resistance_sidecar(
    simulation_csv_path: Optional[Path],
    full_df: pd.DataFrame | _RegionalLayout,
    selected_time_steps: Iterable[int],
    prevalence_targets: pd.DataFrame,
    conditional_targets: pd.DataFrame,
    *,
    chunk_size: int = REGIONAL_CHUNK_ROWS,
    regional_workers: int = 1,
) -> Tuple[Optional[pd.DataFrame], Optional[str]]:
    if simulation_csv_path is None:
        return None, "Unavailable: compatible Full artifact path is unknown"
    simulation_csv_path = Path(simulation_csv_path)
    sidecar_path = _regional_sidecar_path(simulation_csv_path)
    if sidecar_path is None:
        return None, "Unavailable: selected Full artifact has no valid run/repeat identity"
    if not sidecar_path.exists():
        return None, f"Unavailable: regional sidecar is absent ({sidecar_path.name})"

    artifact_id = extract_simulation_run_id(simulation_csv_path)
    sidecar_id = re.fullmatch(r"regional_resistance_([0-9]{6,7}(?:_repeat_[1-9][0-9]*)?)", sidecar_path.stem)
    if sidecar_id is None or sidecar_id.group(1) != artifact_id:
        raise ValueError("Regional resistance sidecar run/repeat artifact identity mismatch")
    required_identity = {"schema_version", "time_step", "run_id", "regional_resistance_collected"}
    names = get_csv_columns(sidecar_path)
    header_columns = set(names)
    missing_identity = sorted(required_identity - header_columns)
    if missing_identity:
        raise ValueError(f"Regional resistance sidecar missing identity fields: {missing_identity}")

    layout = full_df if isinstance(full_df, _RegionalLayout) else _regional_layout(full_df)
    bacteria, drugs = layout.bacteria, layout.drugs
    expected = set(required_identity)
    for region, _ in REGIONAL_RESISTANCE_REGIONS:
        for bacterium in bacteria:
            prefix = f"regional_resistance_{region}_{bacterium}"
            expected.add(f"{prefix}_infected_count")
            for drug in drugs:
                expected.add(f"{prefix}_{drug}_positive_count")
                expected.add(f"{prefix}_{drug}_any_r_sum")
    missing = sorted(expected - header_columns)
    extra = sorted(header_columns - expected)
    if missing or extra:
        raise ValueError(f"Regional resistance sidecar axes are incomplete (missing={len(missing)}, extra={len(extra)})")

    prevalence_pairs, conditional_pairs = _regional_pairs(layout, prevalence_targets, conditional_targets)
    selected_pairs = sorted(prevalence_pairs | conditional_pairs)
    infected_columns = [
        f"regional_resistance_{region}_{bacterium}_infected_count"
        for region, _ in REGIONAL_RESISTANCE_REGIONS
        for bacterium in bacteria
    ]
    positive_limits = {}
    sum_limits = {}
    for region, _ in REGIONAL_RESISTANCE_REGIONS:
        for bacterium, drug in selected_pairs:
            prefix = f"regional_resistance_{region}_{bacterium}_{drug}"
            positive = f"{prefix}_positive_count"
            positive_limits[positive] = f"regional_resistance_{region}_{bacterium}_infected_count"
            if (bacterium, drug) in conditional_pairs:
                sum_limits[f"{prefix}_any_r_sum"] = positive
    use_columns = sorted([*required_identity, *infected_columns, *positive_limits, *sum_limits])
    selected_steps = {int(step) for step in selected_time_steps}
    retained_chunks = None
    if regional_workers > 1 and 1 <= chunk_size <= REGIONAL_CHUNK_ROWS:
        from .regional_csv import read_window

        retained_chunks = read_window(
            sidecar_path, names, REGIONAL_RESISTANCE_SCHEMA, REGIONAL_RESISTANCE_REGIONS,
            layout, selected_steps, use_columns, chunk_size, regional_workers,
        )
    if retained_chunks is None:
        retained_chunks, peak_chunk_rows = _read_regional_projection(
            sidecar_path, layout, selected_steps, use_columns, chunk_size,
            infected_columns, positive_limits, sum_limits,
        )
    else:
        peak_chunk_rows = min(len(layout.steps), chunk_size)
    sidecar = (
        pd.concat(retained_chunks, ignore_index=True)
        if retained_chunks
        else pd.DataFrame(columns=use_columns)
    )
    sidecar.attrs.update({
        "bacteria": bacteria,
        "drugs": drugs,
        "path": str(sidecar_path),
        "prevalence_pairs": prevalence_pairs,
        "conditional_pairs": conditional_pairs,
        "loaded_columns": tuple(use_columns),
        "peak_chunk_rows": peak_chunk_rows,
    })
    return sidecar, None


def _read_regional_projection(
    sidecar_path, layout, selected_steps, use_columns, chunk_size,
    infected_columns, positive_limits, sum_limits,
):
    """General reader for historical inputs and callers without a parallel allocation."""
    full_steps, expected_run_id = layout.steps, layout.run_id
    retained_chunks = []
    offset = 0
    peak_chunk_rows = 0
    previous_step = None

    def chunks():
        with pd.read_csv(
            sidecar_path, usecols=use_columns, chunksize=chunk_size, low_memory=False
        ) as reader:
            yield from reader

    for chunk in chunks():
        peak_chunk_rows = max(peak_chunk_rows, len(chunk))
        if set(chunk["schema_version"].astype(str)) != {REGIONAL_RESISTANCE_SCHEMA}:
            raise ValueError("Regional resistance sidecar schema version mismatch")
        markers = pd.to_numeric(chunk["regional_resistance_collected"], errors="coerce")
        if pd.api.types.is_bool_dtype(markers) or markers.isna().any() or not markers.eq(1).all():
            raise ValueError("Regional resistance sidecar collection marker must be 1")
        side_steps = pd.to_numeric(chunk["time_step"], errors="raise")
        if (
            pd.api.types.is_bool_dtype(side_steps)
            or side_steps.isna().any()
            or not np.isfinite(side_steps).all()
            or not side_steps.eq(np.floor(side_steps)).all()
        ):
            raise ValueError("Regional resistance sidecar time_step must be finite integers")
        side_steps = side_steps.astype("int64")
        if (
            side_steps.duplicated().any()
            or not side_steps.is_monotonic_increasing
            or (
                previous_step is not None
                and not side_steps.empty
                and int(side_steps.iloc[0]) <= previous_step
            )
        ):
            raise ValueError(
                "Regional resistance sidecar time_step rows must be unique and increasing"
            )
        if not side_steps.empty:
            previous_step = int(side_steps.iloc[-1])
        expected_steps = full_steps.iloc[offset : offset + len(chunk)]
        if side_steps.tolist() != expected_steps.tolist():
            raise ValueError("Regional resistance sidecar time rows do not match selected Full artifact")
        side_run_ids = pd.to_numeric(chunk["run_id"], errors="raise")
        if (
            pd.api.types.is_bool_dtype(side_run_ids)
            or side_run_ids.isna().any()
            or not side_run_ids.eq(expected_run_id).all()
        ):
            raise ValueError("Regional resistance sidecar run_id does not match selected Full artifact")

        _validate_regional_values(chunk, infected_columns, positive_limits, sum_limits)
        selected = side_steps.isin(selected_steps)
        if selected.any():
            retained_chunks.append(chunk.loc[selected].copy())
        offset += len(chunk)
    if offset == 0:
        raise ValueError("Regional resistance sidecar has no observation rows")
    if offset != len(full_steps):
        raise ValueError("Regional resistance sidecar time rows do not match selected Full artifact")
    return retained_chunks, peak_chunk_rows


def _calculate_regional_resistance_table(
    sidecar: Optional[pd.DataFrame],
    prevalence_targets: pd.DataFrame,
    conditional_targets: pd.DataFrame,
) -> Tuple[pd.DataFrame, Optional[str]]:
    columns = REGIONAL_COLUMNS
    if sidecar is None:
        return pd.DataFrame(columns=columns), "Unavailable: regional sidecar was not loaded"
    bacteria = sidecar.attrs["bacteria"]
    drugs = sidecar.attrs["drugs"]
    # pandas copies frame attrs into every extracted Series. Keep the large
    # projection and reference metadata on the caller's frame only.
    sidecar = sidecar.copy(deep=False)
    sidecar.attrs = {}
    # Same resolution as the loader, so each emitted pair counts at most once.
    aliases = _regional_bacteria_aliases(bacteria)
    prevalence_pairs, _ = _regional_target_pairs(prevalence_targets, aliases, drugs)
    conditional_pairs, _ = _regional_target_pairs(conditional_targets, aliases, drugs)
    rows = []
    for region, label in REGIONAL_RESISTANCE_REGIONS:
        prevalence, conditional = [], []
        for bacterium in bacteria:
            infected = float(sidecar[f"regional_resistance_{region}_{bacterium}_infected_count"].sum())
            for drug in drugs:
                pair = (bacterium, drug)
                if pair not in prevalence_pairs and pair not in conditional_pairs:
                    continue
                prefix = f"regional_resistance_{region}_{bacterium}_{drug}"
                positive = float(sidecar[f"{prefix}_positive_count"].sum())
                if pair in prevalence_pairs and infected > 0:
                    prevalence.append(100.0 * positive / infected)
                if pair in conditional_pairs and positive > 0:
                    resistance_sum = float(sidecar[f"{prefix}_any_r_sum"].sum())
                    conditional.append(100.0 * resistance_sum / positive)
        rows.append({
            "Region": label,
            REGIONAL_PREVALENCE: float(np.mean(prevalence)) if prevalence else np.nan,
            "Prevalence pairs": len(prevalence),
            REGIONAL_CONDITIONAL: float(np.mean(conditional)) if conditional else np.nan,
            "Conditional pairs": len(conditional),
        })
    return pd.DataFrame(rows, columns=columns), None


def _write_regional_resistance_summary(handle, table: pd.DataFrame, unavailable: Optional[str], window: str) -> None:
    handle.write("Regional Resistance Summary\n")
    handle.write(f"Observation window: {window}\n")
    handle.write("Descriptive only; these regional values do not change the calibration score. Ratios sum time within each eligible bacterium-drug pair, then weight contributing pairs equally.\n")
    if unavailable:
        handle.write(f"{unavailable}\n\n")
        return
    rendered = table.copy()
    for column in (REGIONAL_PREVALENCE, REGIONAL_CONDITIONAL):
        rendered[column] = rendered[column].map(lambda value: "---" if pd.isna(value) else f"{value:.6f}")
    handle.write(_render_table_with_alignment(rendered, left_columns={"Region"}))
    handle.write("\n\n")


def _display_bacterium_region_death_counts(table: pd.DataFrame) -> pd.DataFrame:
    """Return the stable report/CSV view without adding a cross-bacterium total."""
    if table.empty:
        return table.copy()
    display = table.copy()
    display["Bacterium"] = display["Bacterium"].map(_display_bacteria_slug)
    return display.sort_values(
        "Bacterium",
        key=lambda values: values.str.casefold(),
        kind="stable",
    ).reset_index(drop=True)


def _write_bacterium_region_death_counts(
    handle,
    table: pd.DataFrame,
    unavailable: Optional[str],
    *,
    requested_window: str,
    observed_window: str,
    observed_days: int,
    window_years: float,
    scale_factor: float,
    source_csv: object,
    artifact_id: Optional[str],
) -> None:
    handle.write(
        "Deaths among people actively infected, by bacterium and home region\n"
    )
    handle.write("Observation policy: baseline policy 0.\n")
    handle.write(f"Requested window: {requested_window}.\n")
    handle.write(f"Observed window: {observed_window}.\n")
    handle.write(f"Observed daily rows: {observed_days}.\n")
    handle.write(f"Simulation source CSV: {source_csv}\n")
    handle.write(f"Source artifact identity: {artifact_id or 'unavailable'}.\n")
    handle.write(
        f"Scaling: raw window count / {window_years:.6g} simulated years "
        f"x {scale_factor:.10g} population scale.\n"
    )
    handle.write(DEATH_ASSOCIATION_DESCRIPTION + "\n")
    if unavailable:
        handle.write(f"Unavailable: {unavailable}\n\n")
        return
    if table.empty:
        handle.write(
            "Unavailable: no bacterium-by-home-region death associations.\n\n"
        )
        return
    handle.write(
        "No cross-bacterium grand total is defined or shown. All regions is "
        "only the within-bacterium sum of the six mutually exclusive home-region "
        "cells before display rounding.\n"
    )
    rendered = table.copy()
    for column in rendered.columns:
        if column != "Bacterium":
            rendered[column] = rendered[column].map(_format_count)
    handle.write(_render_table_with_alignment(rendered, left_columns={"Bacterium"}))
    handle.write("\n\n")


def _gather_calibration_context(
    config: Optional[PlotConfig] = None,
    *,
    resistance_only: bool = False,
    expected_run_id: int | None = None,
) -> Optional[Dict[str, object]]:
    """Collect shared calibration tables for reuse across outputs."""

    config = config or PlotConfig()
    targets = CalibrationTargets.load(REPO_ROOT)

    data_cache = DataCache()
    # Use column subsetting - calibration only needs grouped plot columns
    df = data_cache.get_simulation_data(
        csv_file=config.simulation_csv,
        use_column_subset=True,
        include_detail_plots=False,
    )
    if df is None or df.empty:
        return None

    # Check the entire native file before selecting baseline policy rows.
    check_snapshot_rows(df, expected_run_id)
    simulation_csv_path = data_cache.get_simulation_csv_path()
    loaded_source = data_cache.get_simulation_source_fingerprint()

    # Integer simulation days, rather than rounded elapsed-year output, define
    # admission. Work on a shallow frame copy so cache-owned input is unchanged.
    df = _select_baseline_policy_rows(df).copy(deep=False)
    steps = _model_time_steps(df)
    _require_single_run_identity(df, "Calibration")
    df["time_step"] = steps
    df["time_in_years"] = steps / 365.0
    df["calendar_year"] = config.start_year + df["time_in_years"]
    if not steps.is_monotonic_increasing:
        df = df.sort_values("time_step", kind="stable")
    window_years_before = max(0, int(getattr(config, "calibration_window_years_before", 0)))
    window_years_after = max(0, int(getattr(config, "calibration_window_years_after", 0)))
    year_df = _ensure_year_slice(
        df,
        df["calendar_year"],
        targets.target_year,
        window_years_before=window_years_before,
        window_years_after=window_years_after,
    )

    try:
        window_years = _validate_calibration_window(
            year_df,
            targets.target_year,
            simulation_start_year=config.start_year,
            window_years_before=window_years_before,
            window_years_after=window_years_after,
        )
    except CalibrationWindowError as error:
        available = df["calendar_year"]
        first_available = int(np.floor(available.min()))
        last_available = int(np.floor(available.max()))
        # A short, uninterrupted run can still produce ordinary plots.
        # Keep gaps, mixed identities and duplicates as data errors.
        end_step = (targets.target_year + window_years_after + 1 - config.start_year) * 365
        short_run = (
            0 < len(steps) < end_step
            and steps.min() == 0
            and steps.max() == len(steps) - 1
            and steps.is_unique
        )
        error_type = CalibrationWindowNotReached if short_run else CalibrationWindowError
        raise error_type(
            f"{error} Available baseline years: {first_available}-{last_available}; "
            f"source: {simulation_csv_path}."
        ) from error
    scale_factor = _compute_population_scale(year_df, targets.world_population)
    calibration_window_label = _calibration_window_label(
        targets.target_year,
        window_years_before,
        window_years_after,
    )
    calibration_window_year_range = _calibration_window_year_range(
        targets.target_year,
        window_years_before,
        window_years_after,
    )
    resistance_window_df = year_df
    resistance_expanded_df = year_df
    resistance_window_label = calibration_window_label
    resistance_expanded_label = calibration_window_label

    resistance_targets, resistance_average_targets = _load_resistance_targets(targets)
    microbiome_resident_targets = _load_bacteria_drug_matrix(
        targets.microbiome_resident_path, references=targets.references
    )
    resistance_df = _calculate_resistance_table(
        df,
        resistance_window_df,
        resistance_expanded_df,
        resistance_targets,
        average_targets=resistance_average_targets,
        microbiome_targets=microbiome_resident_targets,
        window_label=resistance_window_label,
        expanded_label=resistance_expanded_label,
    )

    # Preserve the full 42-slot layout for reading vectors. Drop the two
    # inactive organisms only after decoding them, before comparisons.
    def explicit_organisms(table):
        if isinstance(table, pd.DataFrame) and "Bacteria" in table:
            return table.loc[~table["Bacteria"].map(_is_infection_death_excluded_bacteria)].copy()
        return table

    resistance_df = explicit_organisms(resistance_df)
    if "Bacteria" in resistance_df:
        # Retain the frozen benchmarks for inspection. Their applicability
        # to uncomplicated acquired syphilis has not been established.
        syphilis = resistance_df["Bacteria"].map(_slugify_bacteria_value).eq("treponema_pallidum")
        for col in RESISTANCE_INCLUDED.values():
            if col in resistance_df:
                resistance_df.loc[syphilis, col] = False
    # Figure 12 only needs the global benchmark. Loading regional and
    # mortality files here would repeat the full summary's input validation
    # and table generation, even on a plots-only request.
    if resistance_only:
        return {
            "targets": targets,
            "resistance_df": resistance_df,
            "resistance_window_label": resistance_window_label,
            "resistance_expanded_label": resistance_expanded_label,
        }

    headline_df = _build_headline_table(df, year_df, targets, scale_factor, window_years)
    testing_summary_df = _calculate_testing_summary_table(year_df, calibration_window_year_range)
    microbiome_df = _calculate_microbiome_resistance_table(year_df, targets.microbiome_target)
    drug_class_df = _calculate_drug_class_table(
        year_df, targets.drug_class_targets, scale_factor, references=targets.references
    )
    drug_class_history_df = _calculate_drug_class_history_table(
        df,
        df["calendar_year"],
        targets.drug_class_targets,
        simulation_start_year=config.start_year,
        references=targets.references,
    )
    from .regional_overlap import take_regional_report

    regional_resistance_df = take_regional_report(
        simulation_csv_path, loaded_source, df, year_df["time_step"],
        resistance_targets, resistance_average_targets,
    )
    regional_unavailable = None
    if regional_resistance_df is None:
        regional_sidecar, regional_unavailable = _load_regional_resistance_sidecar(
            simulation_csv_path,
            df,
            year_df["time_step"],
            resistance_targets,
            resistance_average_targets,
        )
        regional_resistance_df, calculated_unavailable = _calculate_regional_resistance_table(
            regional_sidecar,
            resistance_targets,
            resistance_average_targets,
        )
        regional_unavailable = regional_unavailable or calculated_unavailable
    regional_resistance_df = explicit_organisms(regional_resistance_df)
    overall_resistance = _calculate_overall_resistance(resistance_df)
    bacteria_burden_df = _calculate_bacteria_burden_table(year_df, targets, scale_factor, window_years)
    (
        calibration_window_new_infections_df,
        calibration_window_new_infections_total,
        scalar_new_infections_total,
    ) = _calculate_calibration_window_new_infection_totals(year_df)
    resistance_incidence_locus_df = _calculate_resistance_incidence_locus_table(year_df)
    serious_resistance_locus_df = _calculate_serious_resistance_locus_table(year_df)
    resistance_incidence_locus_df = explicit_organisms(resistance_incidence_locus_df)
    serious_resistance_locus_df = explicit_organisms(serious_resistance_locus_df)
    death_observations, scoped_death_unavailable = load_scoped_death_observations(
        simulation_csv_path,
        df,
        year_df["time_step"],
        loaded_source=loaded_source,
    )
    scoped_death_tables = calculate_scoped_death_tables(
        death_observations,
        year_df,
        window_years=window_years,
        scale_factor=scale_factor,
        observation_window=f"{calibration_window_year_range}; baseline policy 0",
        unavailable=scoped_death_unavailable,
    )
    bacterium_region_deaths_df, bacterium_region_deaths_unavailable = (
        calculate_bacterium_region_death_counts(
            year_df,
            window_years=window_years,
            scale_factor=scale_factor,
        )
    )

    return {
        "resistance_incidence_locus_df": resistance_incidence_locus_df,
        "serious_resistance_locus_df": serious_resistance_locus_df,
        "age_region_death_rate_df": scoped_death_tables.age_region_rates,
        "scoped_death_tables": scoped_death_tables,
        "bacterium_region_deaths_df": bacterium_region_deaths_df,
        "bacterium_region_deaths_unavailable": bacterium_region_deaths_unavailable,
        "config": config,
        "targets": targets,
        "df": df,
        "year_df": year_df,
        "scale_factor": scale_factor,
        "window_years": window_years,
        "calibration_window_label": calibration_window_label,
        "calibration_window_year_range": calibration_window_year_range,
        "resistance_window_df": resistance_window_df,
        "resistance_window_label": resistance_window_label,
        "resistance_expanded_df": resistance_expanded_df,
        "resistance_expanded_label": resistance_expanded_label,
        "headline_df": headline_df,
        "testing_summary_df": testing_summary_df,
        "microbiome_df": microbiome_df,
        "drug_class_df": drug_class_df,
        "drug_class_history_df": drug_class_history_df,
        "resistance_df": resistance_df,
        "resistance_targets": resistance_targets,
        "regional_resistance_df": regional_resistance_df,
        "regional_resistance_unavailable": regional_unavailable,
        "resistance_average_targets": resistance_average_targets,
        "microbiome_resident_targets": microbiome_resident_targets,
        "overall_resistance": overall_resistance,
        "bacteria_burden_df": bacteria_burden_df,
        "calibration_window_new_infections_df": calibration_window_new_infections_df,
        "calibration_window_new_infections_total": calibration_window_new_infections_total,
        "scalar_new_infections_total": scalar_new_infections_total,
        "reserve_drug_stats": _calculate_reserve_drug_stats(year_df, targets.drug_class_targets),
        "simulation_csv_path": simulation_csv_path,
    }


def _ensure_year_slice(
    df: pd.DataFrame,
    calendar_year: pd.Series,
    target_year: int,
    *,
    window_years_before: int = 0,
    window_years_after: int = 0,
) -> pd.DataFrame:
    """Return only the requested interval; unavailable periods remain empty."""

    if df.empty or calendar_year.empty:
        return df.iloc[0:0]

    window_years_before = max(0, int(window_years_before))
    window_years_after = max(0, int(window_years_after))

    start_year = target_year - window_years_before
    end_year = target_year + window_years_after + 1
    years = pd.to_numeric(calendar_year, errors="coerce")
    selected = years.ge(start_year) & years.lt(end_year)
    # Sorted native days normally occupy one interval. Slice the existing
    # blocks only when the original label-aware mask proves that exact range.
    if selected.index.equals(df.index):
        rows = np.flatnonzero(selected.to_numpy(dtype=bool, na_value=False))
        if not rows.size:
            return df.iloc[:0]
        if rows[-1] - rows[0] + 1 == rows.size:
            return df.iloc[rows[0]:rows[-1] + 1]
    return df.loc[selected]


def _estimate_window_years(frame: pd.DataFrame) -> float:
    """Estimate duration of the supplied window in simulation years."""

    if frame is None or frame.empty:
        return 0.0

    if "time_step" in frame.columns:
        time_values = pd.to_numeric(frame["time_step"], errors="coerce")
        time_values = time_values.dropna()
        if not time_values.empty:
            span_days = float(time_values.max() - time_values.min()) + 1.0
            if span_days > 0.0:
                return span_days / 365.0

    if "calendar_year" in frame.columns:
        year_values = pd.to_numeric(frame["calendar_year"], errors="coerce")
        year_values = year_values.dropna()
        if not year_values.empty:
            span_years = float(year_values.max() - year_values.min())
            if span_years > 0.0:
                return span_years

    return max(len(frame) / 365.0, 0.0)


def _calibration_window_year_range(target_year: int, years_before: int, years_after: int) -> str:
    start_year = int(target_year) - max(0, int(years_before))
    end_year = int(target_year) + max(0, int(years_after))
    return str(start_year) if start_year == end_year else f"{start_year}-{end_year}"


def _calibration_window_label(target_year: int, years_before: int, years_after: int) -> str:
    return f"{_calibration_window_year_range(target_year, years_before, years_after)} calibration window"


def _format_delta(sim_value: Optional[float], target: Optional[float]) -> Optional[float]:
    if sim_value is None or target is None or pd.isna(sim_value) or pd.isna(target):
        return np.nan
    return sim_value - target


def _safe_divide(numerator: float, denominator: float) -> Optional[float]:
    if denominator <= 0:
        return None
    return numerator / denominator


def _safe_mean(series: pd.Series) -> Optional[float]:
    if series.empty:
        return None
    value = series.mean(skipna=True)
    return float(value) if not pd.isna(value) else None


def _parse_numeric_vector_cell(value: object) -> List[float]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "null"}:
        return []
    text = text.strip("[]()")
    if not text:
        return []
    parts = [part.strip() for part in re.split(r"[;,]", text) if part.strip()]
    if len(parts) == 1 and " " in parts[0]:
        parts = [part.strip() for part in re.split(r"\s+", parts[0]) if part.strip()]

    values: List[float] = []
    for part in parts:
        try:
            values.append(float(part))
        except ValueError:
            values.append(float("nan"))
    return values


def _observed_sum(frame: pd.DataFrame, column: str, legacy: Optional[str] = None) -> float:
    """Keep measured zero distinct from missing or incomplete observations."""
    if column not in frame and legacy is not None:
        column = legacy
    if column not in frame or frame.empty:
        return np.nan
    values = pd.to_numeric(frame[column], errors="coerce")
    return float(values.sum()) if values.notna().all() else np.nan


def _acquisition_sum(
    frame: pd.DataFrame, slugs: Set[str], suffix: str, legacy_suffix: str,
) -> float:
    return sum(
        _observed_sum(
            frame, f"{slug}_infection_acquisition_events_{suffix}",
            f"{slug}_newly_infected_{legacy_suffix}",
        )
        for slug in slugs
    )


def _acquisition_totals(frame: pd.DataFrame, slugs: Set[str]) -> Tuple[float, float]:
    """Home regions cover all acquisition events, including the hospital subset."""
    total = 0.0
    hospital = 0.0
    regions = [region for region, _ in REGIONAL_RESISTANCE_REGIONS]
    for slug in slugs:
        home = sum(_acquisition_sum(frame, {slug}, f"home_region_{r}", r) for r in regions)
        if not np.isfinite(home):
            # Carrier status is a separate partition of the same events.
            home = sum(
                _acquisition_sum(frame, {slug}, f"{status}_at_acquisition", status)
                for status in ("carrier", "non_carrier")
            )
        total += home
        hospital += sum(
            _acquisition_sum(frame, {slug}, f"hospital_{r}", f"hospital_{r}")
            for r in regions
        )
    return total, hospital


def _ordered_bacteria_slugs_from_columns(df: pd.DataFrame) -> List[str]:
    suffix = "_currently_infected"
    slugs: List[str] = []
    seen: Set[str] = set()
    for column in df.columns:
        if not column.endswith(suffix):
            continue
        slug = column[: -len(suffix)]
        if slug == "total":
            continue
        canonical = _canonicalize_bacteria_slug(slug)
        if canonical not in seen:
            seen.add(canonical)
            slugs.append(canonical)
    return slugs


def _display_bacteria_slug(slug: str) -> str:
    canonical = _canonicalize_bacteria_slug(slug)
    return BACTERIA_DISPLAY_NAME_OVERRIDES.get(canonical, canonical.replace("_", " "))


def _format_count(value: object) -> str:
    numeric = _coerce_float(value)
    if numeric is None or not np.isfinite(numeric):
        return "---"
    return f"{int(round(numeric)):,.0f}"


def _calculate_calibration_window_new_infection_totals(
    df: pd.DataFrame,
) -> Tuple[pd.DataFrame, Optional[float], Optional[float]]:
    columns = ["Bacteria", "Total new active infections"]
    people = _observed_sum(df, "infection_acquisition_people_count", "newly_infected_count")
    scalar_total = float(people) if np.isfinite(people) else None
    vector = "infection_acquisition_events_by_bacteria"
    if vector not in df:
        vector = "new_active_infections_by_bacteria"
    if df.empty or vector not in df:
        return pd.DataFrame(columns=columns), None, scalar_total

    totals = None
    for value in df[vector]:
        values = np.asarray(_parse_numeric_vector_cell(value), dtype=float)
        if not values.size or not np.isfinite(values).all() or (values < 0).any():
            return pd.DataFrame(columns=columns), None, scalar_total
        if totals is None:
            totals = np.zeros_like(values)
        if len(values) != len(totals):
            return pd.DataFrame(columns=columns), None, scalar_total
        totals += values


    slugs = _ordered_bacteria_slugs_from_columns(df)
    if len(slugs) < len(totals):
        slugs = slugs + [f"bacterium_index_{idx + 1}" for idx in range(len(slugs), len(totals))]

    rows = []
    for idx, total in enumerate(totals):
        slug = slugs[idx] if idx < len(slugs) else f"bacterium_index_{idx + 1}"
        if slug in INFECTION_DEATH_EXCLUDED_BACTERIA_SLUGS:
            continue
        label = _display_bacteria_slug(slug) if not slug.startswith("bacterium_index_") else slug.replace("_", " ")
        rows.append({
            "Bacteria": label,
            "Total new active infections": total,
        })

    result = pd.DataFrame(rows, columns=columns)
    result.sort_values(
        by=["Total new active infections", "Bacteria"],
        ascending=[False, True],
        kind="mergesort",
        inplace=True,
    )
    result["Total new active infections"] = result["Total new active infections"].map(_format_count)
    return result.reset_index(drop=True), float(totals.sum()), scalar_total


def _calculate_testing_summary_table(
    year_df: pd.DataFrame,
    window_label: str,
) -> pd.DataFrame:
    mean_column = f"{window_label} window mean (%)"
    columns = ["Metric", mean_column, "Window", "Notes"]
    if year_df.empty or "total_currently_infected" not in year_df.columns:
        return pd.DataFrame(columns=columns)

    total_infected = pd.to_numeric(year_df["total_currently_infected"], errors="coerce")
    valid_mask = total_infected > 0
    if not valid_mask.any():
        return pd.DataFrame(columns=columns)

    def _mean_testing_percent(suffix: str) -> Optional[float]:
        matching_cols = [
            col
            for col in year_df.columns
            if col.endswith(suffix) and not col.startswith("helicobacter_pylori_")
        ]
        if not matching_cols:
            return None

        numerator = year_df[matching_cols].apply(pd.to_numeric, errors="coerce").sum(axis=1)
        proportion = numerator[valid_mask] / total_infected[valid_mask]
        return _safe_mean(proportion * 100.0)

    records = []

    bacterial_identification_mean = _mean_testing_percent("_infected_with_test_identified")
    if bacterial_identification_mean is not None:
        records.append(
            {
                "Metric": "Bacterial identification done",
                mean_column: bacterial_identification_mean,
                "Window": window_label,
                "Notes": "Descriptive measure across the 40 active categories",
            }
        )

    resistance_testing_mean = _mean_testing_percent("_infected_with_test_for_resistance")
    if resistance_testing_mean is not None:
        records.append(
            {
                "Metric": "Resistance testing done",
                mean_column: resistance_testing_mean,
                "Window": window_label,
                "Notes": "Descriptive measure across the 40 active categories",
            }
        )

    return pd.DataFrame(records, columns=columns)


def _slugify_value(name: str) -> str:
    return name.strip().lower().replace(" ", "_")


BACTERIA_SLUG_NORMALIZATION_OVERRIDES: Dict[str, str] = {
    "p_stuartii": "providencia_stuartii",
}


BACTERIA_DISPLAY_NAME_OVERRIDES: Dict[str, str] = {
    "providencia_stuartii": "Providencia stuartii",
}

INFECTION_DEATH_EXCLUDED_BACTERIA_SLUGS: Set[str] = {
    "helicobacter_pylori",
    "mdr_mycobacterium_tuberculosis",
}


def _is_infection_death_excluded_bacteria(name: object) -> bool:
    clean_name = re.sub(r"\s+\*$", "", str(name or "").strip())
    return _slugify_bacteria_value(clean_name) in INFECTION_DEATH_EXCLUDED_BACTERIA_SLUGS


# Expert-informed placeholders for the percentage of infections acquired in
# hospital. The inline notes give qualitative rationale, not row-level sources.
# Keys match the canonicalized slug form (lower-case, spaces, no underscores).
_HA_PCT_TARGETS: Dict[str, float] = {
    "acinetobacter baumannii":                   65.0,  # ESKAPE; ICU/VAP ~60-80%
    "bacteroides fragilis":                       30.0,  # post-surgical intra-abdominal ~20-40%
    "bordetella pertussis":                        5.0,  # occasionally nosocomial in neonates
    "burkholderia cepacia complex":               65.0,  # CF centres / CGD ~50-80%
    "campylobacter jejuni":                        2.0,  # foodborne; very rare HA
    "chlamydia trachomatis":                       1.0,  # STI; negligible HA
    "citrobacter spp.":                           45.0,  # opportunistic; device-associated ~40-55%
    "clostridioides difficile":                   50.0,  # classic HAI ~40-60%
    "enterobacter cloacae":                       45.0,  # nosocomial ~40-55%
    "enterobacter spp.":                          45.0,
    "enterococcus faecalis":                      30.0,  # UTI/wound HA ~20-40%
    "enterococcus faecium":                       50.0,  # VRE; BSI/UTI ~40-60%
    "escherichia coli":                           15.0,  # CAUTI/BSI ~10-20%
    "haemophilus influenzae":                     10.0,  # mainly community; HA neonates/elderly
    "helicobacter pylori":                        10.0,  # endoscopy-related seeding possible
    "invasive non-typhoidal salmonella spp.":     10.0,
    "klebsiella pneumoniae":                      40.0,  # HAI ~30-50%
    "legionella pneumophila":                     20.0,  # hospital water systems ~15-30%
    "listeria monocytogenes":                     10.0,  # foodborne; HA in immunocompromised
    "mdr mycobacterium tuberculosis":              8.0,
    "moraxella catarrhalis":                      10.0,
    "morganella spp.":                            40.0,  # UTI/wound HA ~30-50%
    "mycoplasma genitalium":                       1.0,  # STI
    "mycoplasma pneumoniae":                       8.0,  # community; HA in elderly/outbreaks
    "neisseria gonorrhoeae":                       1.0,  # STI
    "neisseria meningitidis":                     20.0,  # HA in infants/elderly ~15-25%
    "proteus spp.":                               30.0,  # catheter-associated ~25-35%
    "providencia stuartii":                       65.0,  # long-term-care catheter ~60-75%
    "pseudomonas aeruginosa":                     45.0,  # VAP/wound HA ~35-55%
    "salmonella enterica serovar paratyphi a":     3.0,
    "salmonella enterica serovar typhi":           3.0,
    "serratia spp.":                              50.0,  # ICU/NICU ~40-60%
    "shigella spp.":                               2.0,  # foodborne/waterborne
    "staphylococcus aureus":                      25.0,  # MRSA/SSTI HA ~20-30%
    "staphylococcus epidermidis":                 75.0,  # device/implant ~70-85%
    "stenotrophomonas maltophilia":               70.0,  # ventilated/immunocompromised ~60-80%
    "streptococcus agalactiae":                   30.0,  # neonatal/obstetric HA ~20-35%
    "streptococcus pneumoniae":                   10.0,  # mostly community; HA in elderly
    "streptococcus pyogenes":                     10.0,
    "treponema pallidum":                          1.0,  # STI
    "vibrio cholerae":                             2.0,  # waterborne
    "yersinia enterocolitica":                     3.0,
}

# ── Expert-informed target: hospital any-R% ÷ community any-R% ───────────────
# Values represent the expected ratio of "% newly infected with any resistance"
# in hospital-acquired vs community-acquired infections. Surveillance and
# clinical literature inform the ordering, but these exact values are not
# direct harmonised empirical estimates.
# A ratio of 2.0 means hospital acquisitions are expected to be 2× as likely to
# carry any resistance compared with community acquisitions of the same bug.
_HOSP_COMM_R_RATIO_TARGETS: Dict[str, float] = {
    # ── ESKAPE / critical priority ──
    "acinetobacter baumannii":                    3.5,   # ICU MDR/XDR >> community
    "enterococcus faecium":                       3.5,   # VRE concentrated in hospitals
    "staphylococcus aureus":                      1.5,   # CA-MRSA (USA300 lineage) has substantially eroded H/C gap; global contemporary estimate ~1.4-1.7
    "klebsiella pneumoniae":                      2.8,   # CRE/ESBL heavily nosocomial
    "pseudomonas aeruginosa":                     3.0,   # MDR/XDR VAP strains
    "enterobacter cloacae":                       2.8,   # derepressed AmpC, ESBL in hospitals
    "enterobacter spp.":                          2.5,
    # ── Other healthcare-associated Gram-negatives ──
    "citrobacter spp.":                           2.5,   # AmpC producers; device-associated
    "serratia spp.":                              2.5,   # ICU/NICU clusters
    "morganella spp.":                            2.0,   # catheter UTI
    "proteus spp.":                               2.0,   # catheter UTI
    "providencia stuartii":                       2.5,   # long-term-care MDR
    "stenotrophomonas maltophilia":               2.5,   # intrinsic MDR; ICU ventilated patients
    "burkholderia cepacia complex":               2.0,   # CF centre clusters
    # ── Healthcare-associated Gram-positives ──
    "staphylococcus epidermidis":                 3.5,   # device/implant; high methicillin-R in hospitals
    "enterococcus faecalis":                      2.0,   # less VRE than faecium but HA gap exists
    "clostridioides difficile":                   1.0,   # treatment-drug resistance (vancomycin/fidaxomicin) near-zero in both settings; this metric is not meaningful for C. diff
    # ── Endogenous commensals (moderate gap) ──
    "escherichia coli":                           1.8,   # ESBL community rising; HA still higher
    "bacteroides fragilis":                       1.8,   # post-surgical; moderate gap
    "streptococcus agalactiae":                   1.5,   # neonatal/obstetric HA
    "streptococcus pneumoniae":                   1.0,   # DRSP is community-driven (repeated childhood amoxicillin courses); no meaningful H/C gap
    "haemophilus influenzae":                     1.0,   # beta-lactamase H. influenzae is community-selected (paediatric AMR; no H/C gap)
    "moraxella catarrhalis":                      1.3,
    "streptococcus pyogenes":                     1.2,   # community; minimal HA
    # ── Foodborne / animal reservoir (small gap) ──
    "campylobacter jejuni":                       1.2,   # agricultural ABx drive resistance
    "salmonella enterica serovar typhi":          1.2,
    "salmonella enterica serovar paratyphi a":    1.2,
    "invasive non-typhoidal salmonella spp.":     1.5,   # HA in immunocompromised Africa
    "shigella spp.":                              1.2,   # community/travel
    "yersinia enterocolitica":                    1.2,
    "listeria monocytogenes":                     1.2,
    "vibrio cholerae":                            1.1,   # waterborne; minimal HA dimension
    # ── Environmental / waterborne (negligible/moderate) ──
    "legionella pneumophila":                     1.2,   # environmental; intrinsic R to many
    # ── Obligate human / STIs (no meaningful gap) ──
    "neisseria gonorrhoeae":                      1.0,   # STI; no hospital ecology
    "neisseria meningitidis":                     1.2,   # mostly community; rare outbreaks HA
    "chlamydia trachomatis":                      1.0,   # STI
    "mycoplasma genitalium":                      1.0,   # STI
    "mycoplasma pneumoniae":                      1.1,   # community respiratory
    "treponema pallidum":                         1.0,   # STI
    "bordetella pertussis":                       1.0,   # community; negligible HA
    "mdr mycobacterium tuberculosis":             1.5,   # nosocomial MDR transmission in low-resource
    "helicobacter pylori":                        1.2,   # community; endoscopy re-infection minor
}

# ── Clinically-meaningful "serious resistance" marker drug(s) per bacterium ──
# Instead of averaging across all drugs, the serious-R H:C metric uses only
# the drug(s) whose resistance is clinically alarming for that organism.
# Drug slugs must match simulation output column names exactly.
_SERIOUS_R_DRUGS: Dict[str, List[str]] = {
    # ── GN Enterobacterales → carbapenem ──
    "escherichia coli":                           ["meropenem"],
    "klebsiella pneumoniae":                      ["meropenem"],
    "enterobacter cloacae":                       ["meropenem"],
    "enterobacter spp.":                          ["meropenem"],
    "citrobacter spp.":                           ["meropenem"],
    "serratia spp.":                              ["meropenem"],
    "morganella spp.":                            ["meropenem"],
    "proteus spp.":                               ["meropenem"],
    "providencia stuartii":                       ["meropenem"],
    # ── GN non-fermenters → carbapenem (except S. maltophilia) ──
    "acinetobacter baumannii":                    ["meropenem"],
    "pseudomonas aeruginosa":                     ["meropenem"],
    "stenotrophomonas maltophilia":               ["trim_sulf"],       # intrinsic carbapenem-R; TMP-SMX is key
    "burkholderia cepacia complex":               ["meropenem"],
    # ── Staphylococci → methicillin (flucloxacillin proxy) ──
    "staphylococcus aureus":                      ["flucloxacillin"],
    "staphylococcus epidermidis":                 ["flucloxacillin"],
    # ── Enterococci → vancomycin ──
    "enterococcus faecium":                       ["vancomycin"],
    "enterococcus faecalis":                      ["vancomycin"],
    # ── Anaerobes / C. difficile ──
    "clostridioides difficile":                   ["vancomycin"],
    "bacteroides fragilis":                       ["meropenem"],
    # ── Streptococci ──
    "streptococcus pneumoniae":                   ["penicillin_g"],
    "streptococcus agalactiae":                   ["penicillin_g"],
    "streptococcus pyogenes":                     ["erythromycin"],    # penicillin R ≈ 0%; macrolide R is the concern
    # ── Respiratory / atypicals → macrolide ──
    "haemophilus influenzae":                     ["amoxicillin_clavulanate"],
    "moraxella catarrhalis":                      ["azithromycin"],
    "mycoplasma pneumoniae":                      ["azithromycin"],
    "legionella pneumophila":                     ["azithromycin"],
    "bordetella pertussis":                       ["azithromycin"],
    # ── Foodborne → fluoroquinolone or 3GC ──
    "campylobacter jejuni":                       ["ciprofloxacin"],
    "salmonella enterica serovar typhi":          ["ciprofloxacin"],
    "salmonella enterica serovar paratyphi a":    ["ciprofloxacin"],
    "invasive non-typhoidal salmonella spp.":     ["ceftriaxone"],
    "shigella spp.":                              ["ciprofloxacin"],
    "yersinia enterocolitica":                    ["ciprofloxacin"],
    "listeria monocytogenes":                     ["ampicillin"],
    "vibrio cholerae":                            ["azithromycin"],
    # ── STIs / obligate human ──
    "neisseria gonorrhoeae":                      ["ceftriaxone"],
    "neisseria meningitidis":                     ["ceftriaxone"],
    "chlamydia trachomatis":                      ["azithromycin"],
    "mycoplasma genitalium":                      ["azithromycin"],
    "treponema pallidum":                         ["penicillin_g"],
    # ── Other ──
    "helicobacter pylori":                        ["clarithromycin"],
    # MDR-TB is intentionally omitted: rifampicin resistance is definitional and
    # guaranteed in the model, so rifampicin would make serious-R tautological.
    # Additional TB resistance markers (e.g. FQ/linezolid) should be a separate
    # pre-XDR/XDR-style metric rather than part of this generic serious-R table.
}


def _canonicalize_bacteria_slug(slug: str) -> str:
    normalized = slug.strip().lower()
    return BACTERIA_SLUG_NORMALIZATION_OVERRIDES.get(normalized, normalized)


def _slugify_bacteria_value(name: str) -> str:
    slug = _slugify_value(name)
    return _canonicalize_bacteria_slug(slug)


def _normalize_drug_slug(name: str) -> str:
    slug = _slugify_value(name)
    return DRUG_SLUG_NORMALIZATION_OVERRIDES.get(slug, slug)


def _compute_population_scale(year_df: pd.DataFrame, world_population: Optional[float]) -> float:
    if world_population is None or world_population <= 0:
        return 1.0
    if "total_population" not in year_df:
        return 1.0

    avg_population = year_df["total_population"].mean(skipna=True)
    if pd.isna(avg_population) or avg_population <= 0:
        return 1.0

    return float(world_population / avg_population)


# The V3 prescribing reserve flag overlaps the consumption classes. Keep this
# order aligned with DRUG_RESERVE in src/engine_v3/treatment.rs.
RESERVE_DRUG_SLUGS = (
    "meropenem", "meropenem_vaborbactam", "imipenem_c", "ertapenem",
    "colistin", "linezolid", "tedizolid", "dalbavancin", "teicoplanin",
    "quinu_dalfo", "daptomycin", "ceftolozane_tazobactam", "cefiderocol",
    "ceftazidime_avibactam", "aztreonam_avibactam", "fidaxomicin", "tigecycline",
)


def _calculate_reserve_drug_stats(
    year_df: pd.DataFrame, drug_cfg: Optional[Dict[str, object]],
) -> Dict[str, Optional[float]]:
    """Count one drug-day per current course, including concurrent courses."""
    result = {
        "reserve_drug_share_percent": None,
        "reserve_drug_days": None,
        "total_drug_days": None,
    }
    if year_df.empty or not drug_cfg:
        return result

    # Select only global drug counts. The CSV also contains regional counts
    # with the same suffix and a separate total for distinct people.
    drugs = {drug for group in drug_cfg["classes"] for drug in group["drugs"]}
    columns = [f"{drug}_currently_on_drug" for drug in drugs]
    if not drugs.issuperset(RESERVE_DRUG_SLUGS) or not set(columns).issubset(year_df.columns):
        return result

    counts = year_df[columns].apply(pd.to_numeric, errors="coerce")
    if counts.isna().any().any() or not np.isfinite(counts).all().all() or (counts < 0).any().any():
        return result
    totals = counts.sum()
    total = float(totals.sum())
    reserve = sum(float(totals[f"{drug}_currently_on_drug"]) for drug in RESERVE_DRUG_SLUGS)
    return {
        "reserve_drug_share_percent": 100.0 * reserve / total if total > 0 else None,
        "reserve_drug_days": reserve,
        "total_drug_days": total,
    }


def _build_headline_table(
    df: pd.DataFrame,
    year_df: pd.DataFrame,
    targets: CalibrationTargets,
    scale_factor: float,
    window_years: float,
) -> pd.DataFrame:
    annualization_factor = window_years if np.isfinite(window_years) and window_years > 0 else 1.0

    def _annualize_sum(value: float) -> float:
        if not np.isfinite(value):
            return value
        return value / annualization_factor

    aggregations: Dict[str, Optional[float]] = {}

    missing_scope_columns = [
        column for column in MODEL_SCOPE_DEATH_COLUMNS if column not in year_df.columns
    ]
    if missing_scope_columns:
        raise ValueError(
            "Current simulation-summary schema requires exact model-scope "
            "infection-death columns; missing "
            + ", ".join(missing_scope_columns)
        )
    total_infection_deaths = _annualize_sum(
        float(year_df[list(MODEL_SCOPE_DEATH_COLUMNS)].sum().sum())
    )

    scaled_infection_deaths = total_infection_deaths * scale_factor
    aggregations["infection_deaths_millions"] = (
        scaled_infection_deaths / 1e6 if scaled_infection_deaths else 0.0
    )

    # B07 already merges returns before two consecutive clear days.
    # Summing the separate organism onsets would also count overlapping cases.
    sepsis = _observed_sum(year_df, "sepsis_episode_onset_people_count")
    aggregations["sepsis_incident_cases_millions"] = _annualize_sum(sepsis) * scale_factor / 1e6

    if "currently_taking_drug_count" in year_df:
        people_on_drug = year_df["currently_taking_drug_count"].mean(skipna=True)
        if pd.isna(people_on_drug):
            aggregations["people_on_antibiotics_millions"] = np.nan
        else:
            scaled_people_on_drug = float(people_on_drug) * scale_factor
            aggregations["people_on_antibiotics_millions"] = scaled_people_on_drug / 1e6
    else:
        aggregations["people_on_antibiotics_millions"] = np.nan

    people = _observed_sum(year_df, "infection_acquisition_people_count", "newly_infected_count")
    if np.isfinite(people) and "total_population" in year_df:
        avg_population = float(year_df["total_population"].mean(skipna=False))
        incidence = _safe_divide(_annualize_sum(people), avg_population)
        aggregations["annual_infection_incidence_percent"] = (incidence * 100.0) if incidence is not None else None
    else:
        aggregations["annual_infection_incidence_percent"] = None

    rows = []
    for item in targets.headline_metrics:
        key = item.get("key")
        if key is None:
            continue

        sim_value = aggregations.get(key)
        target_value = item.get("target")
        delta = _format_delta(sim_value, target_value if isinstance(target_value, (int, float)) else None)

        rows.append({
            "Metric": item.get("label", key),
            "Simulation": sim_value,
            "Target": target_value,
            "Delta": delta,
            "Unit": item.get("unit"),
        })

    return pd.DataFrame(rows)


def _reference_frame(path: Optional[Path], references: Optional[ReportInputs]) -> pd.DataFrame:
    """Read verified bytes in reports, retaining path inputs for standalone table helpers."""
    if references is None:
        return pd.DataFrame() if path is None or not path.exists() else pd.read_csv(path)
    if path is None or path != references.directory / path.name:
        raise ReportInputError("The requested table is outside the summary reference set.")
    return pd.read_csv(references.csv(path.name))


def _load_resistance_targets(targets: CalibrationTargets) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Preserve the separately reviewed values and exclusions for each component."""
    frame = _reference_frame(targets.resistance_target_path, targets.references)
    if frame.empty and targets.references is None:
        return frame, frame
    frame = frame.rename(columns={"bacteria": "Bacteria", "value": "target"})
    frame["target"] = pd.to_numeric(frame["target"], errors="raise")
    frame["bacteria_slug"] = frame["Bacteria"].map(_slugify_bacteria_value)
    frame["drug_slug"] = frame["drug"].map(_normalize_drug_slug)
    if not pd.api.types.is_bool_dtype(frame["include_in_score"]):
        raise ReportInputError("Expected boolean resistance target eligibility")
    if frame.loc[frame["include_in_score"], "target"].isna().any():
        raise ReportInputError("An included resistance target has no value")
    if frame.duplicated(["component", "bacteria_slug", "drug_slug"]).any():
        raise ReportInputError("Duplicate resistance reference for one component and pair")
    frame["reason"] = ""
    low_potency = frame["score_exclusion_reason"].str.contains("model_baseline_potency_below", na=False)
    frame.loc[low_potency, "reason"] = "negligible potency"
    prevalence = frame.loc[frame["component"].eq("resistance_prevalence_any_r_positive")]
    severity = frame.loc[frame["component"].eq("resistance_severity_conditional_mean_any_r")]
    if (prevalence.empty or len(frame) != 2 * len(prevalence)
            or set(zip(prevalence.bacteria_slug, prevalence.drug_slug))
            != set(zip(severity.bacteria_slug, severity.drug_slug))):
        raise ReportInputError("Incomplete resistance target components")
    return prevalence, severity


def _load_bacteria_drug_matrix(
    path: Optional[Path],
    dot_reason: Optional[str] = None,
    *,
    references: Optional[ReportInputs] = None,
) -> pd.DataFrame:
    df = _reference_frame(path, references)
    if df.empty:
        return pd.DataFrame(columns=["Bacteria", "drug", "target_raw", "target", "reason", "bacteria_slug", "drug_slug"])

    # Drop metadata columns before melting (these are not drugs)
    metadata_columns = ["notes", "Notes", "NOTES", "note", "Note"]
    df = df.drop(columns=[col for col in metadata_columns if col in df.columns], errors="ignore")

    df = df.melt(id_vars="Bacteria", var_name="drug", value_name="target_raw")
    df["target"] = pd.to_numeric(df["target_raw"], errors="coerce")
    df["reason"] = ""

    if dot_reason:
        dot_mask = df["target_raw"].astype(str).str.strip() == "."
        df.loc[dot_mask, "reason"] = dot_reason

    df["bacteria_slug"] = df["Bacteria"].apply(_slugify_bacteria_value)
    df["drug_slug"] = df["drug"].apply(_slugify_value)
    return df


def _load_bacteria_metric_values(
    path: Optional[Path],
    value_column: str,
    *,
    references: Optional[ReportInputs] = None,
) -> pd.DataFrame:
    columns = ["Bacteria", "value", "notes", "bacteria_slug"]
    df = _reference_frame(path, references)
    if df.empty or value_column not in df.columns:
        return pd.DataFrame(columns=columns)

    metric_df = pd.DataFrame({
        "Bacteria": df["Bacteria"],
        "value": pd.to_numeric(df[value_column], errors="coerce"),
        "notes": df.get("notes"),
    })
    metric_df["bacteria_slug"] = metric_df["Bacteria"].apply(_slugify_bacteria_value)
    return metric_df


def _bacteria_slugs(columns) -> set[str]:
    # Exclude aggregate scalar columns that happen to end with _currently_infected
    # (e.g. total_currently_infected) but are not per-bacteria columns.
    _AGGREGATE_SLUGS = frozenset({"total"})
    return {
        col.replace("_currently_infected", "")
        for col in columns
        if col.endswith("_currently_infected")
        and col.replace("_currently_infected", "") not in _AGGREGATE_SLUGS
    }


def _extract_bacteria_and_drugs(df: pd.DataFrame) -> Tuple[set[str], set[str]]:
    bacteria = _bacteria_slugs(df.columns)
    drugs = {
        col.replace("_currently_on_drug", "")
        for col in df.columns
        if col.endswith("_currently_on_drug")
    }
    return bacteria, drugs - TOPICAL_ONLY_DRUGS


def _resistance_field(frame: pd.DataFrame, column: str, *, count: bool) -> np.ndarray:
    """Read one projected Full column without promoting exact counts to floats."""
    series = frame.get(column)
    if not isinstance(series, pd.Series):
        raise ValueError(f"Resistance reporting requires exactly one field {column}")
    # Plain NumPy integers have no missing-value sentinel. Check signed values
    # before casting. Keep nullable integers and text on the full parser below.
    if isinstance(series.dtype, np.dtype) and series.dtype.kind in "iu":
        values = series.to_numpy()
        if values.dtype.kind == "i" and (values < 0).any():
            raise ValueError(f"{column} requires finite non-negative values")
        return values.astype(np.uint64, copy=False)
    if not (pd.api.types.is_integer_dtype(series) or pd.api.types.is_float_dtype(series)):
        # Numeric text is valid. A boolean must never become a count of 0 or 1.
        series = pd.to_numeric(series.astype(str), errors="coerce")
    if pd.api.types.is_integer_dtype(series):
        if series.isna().any() or (series < 0).any():
            raise ValueError(f"{column} requires finite non-negative values")
        return series.to_numpy(dtype=np.uint64)

    values = series.to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{column} requires finite non-negative values")
    # A decimal or missing CSV token can promote counts to floats. At the
    # precision boundary an adjacent invalid integer can round to the limit.
    if count:
        precision = np.finfo(getattr(series.dtype, "numpy_dtype", series.dtype)).nmant + 1
        if (values >= 2**precision).any() or not np.equal(values, np.floor(values)).all():
            raise ValueError(f"{column} requires exact integer counts")
        return values.astype(np.uint64)
    if (values >= 2**53).any():
        raise ValueError(f"{column} contains a floating sum too large to verify")
    return values


def _infection_counts(
    frame: pd.DataFrame, infected_col: str, positive_count_col: str,
) -> Tuple[np.ndarray, np.ndarray]:
    infected = _resistance_field(frame, infected_col, count=True)
    positive = _resistance_field(frame, positive_count_col, count=True)
    # S01 and S63 describe the same post-rule active records. Validate each
    # day before masking zero exposure or pooling with another day's counts.
    if (positive > infected).any():
        raise ValueError(f"{positive_count_col} positive counts exceed infected counts in {infected_col}")
    return infected, positive


def _compute_resistance_stats(
    frame: pd.DataFrame,
    infected_col: str,
    positive_count_col: str,
) -> Optional[Tuple[float, float]]:
    if frame.empty:
        return None
    return _prevalence_stats(*_infection_counts(frame, infected_col, positive_count_col))


def _prevalence_stats(infected: np.ndarray, positive: np.ndarray) -> Tuple[float, float]:
    mask = infected > 0
    if not mask.any():
        return (np.nan, 0.0)
    total_infected = float(infected[mask].astype(float).sum())
    total_positive = float(positive[mask].astype(float).sum())
    return (total_positive / total_infected * 100.0, total_infected)


def _compute_average_resistant_stats(
    frame: pd.DataFrame,
    sum_any_col: str,
    positive_count_col: str,
) -> Optional[Tuple[float, float, bool]]:
    if frame.empty:
        return None
    slug, marker, _ = positive_count_col.partition("_infected_with_any_r_positive_")
    if marker:
        _, positive = _infection_counts(frame, f"{slug}_currently_infected", positive_count_col)
    else:
        positive = _resistance_field(frame, positive_count_col, count=True)
    return _conditional_stats(frame, sum_any_col, positive_count_col, positive)


def _conditional_stats(
    frame: pd.DataFrame, sum_any_col: str, positive_count_col: str, positive: np.ndarray,
) -> Tuple[float, float, bool]:
    sums = _resistance_field(frame, sum_any_col, count=False)
    # S62 adds one value in [0, 1] for each S63 positive. No positives
    # means exactly zero mass, never permission to use mass as exposure.
    # Match the regional CSV tolerance only on fractional sums. Integer
    # comparisons must remain exact even above the float64 precision limit.
    limit = positive
    if sums.dtype.kind == "f":
        limit = positive.astype(float) + 1e-9
        # The Full loader downcasts floating columns. A large valid integer
        # upper bound may itself round upward at the source precision.
        dtype = frame[sum_any_col].dtype
        if pd.api.types.is_float_dtype(dtype):
            limit = np.maximum(limit, positive.astype(getattr(dtype, "numpy_dtype", dtype)))
    if ((positive == 0) & (sums != 0)).any() or (sums > limit).any():
        raise ValueError(f"{sum_any_col} sums exceed positive counts in {positive_count_col}")
    mask = positive > 0
    if not mask.any():
        return (np.nan, 0.0, False)
    total_any = float(sums[mask].astype(float).sum())
    total_positive = float(positive[mask].astype(float).sum())
    # Retain the statistics tuple shape. A synthetic denominator is never used.
    return (min(total_any / total_positive, 1.0) * 100.0, total_positive, False)


def _compute_microbiome_stats(
    frame: pd.DataFrame,
    presence_col: str,
    resistant_col: str,
) -> Optional[Tuple[float, float]]:
    if frame.empty or presence_col not in frame or resistant_col not in frame:
        return None

    presence_series = frame[presence_col]
    total_presence = float(presence_series.sum(skipna=True))
    if total_presence <= 0:
        return (np.nan, 0.0)

    resistant_series = frame[resistant_col]
    total_resistant = float(resistant_series.sum(skipna=True))
    share = total_resistant / total_presence
    percent = float(share * 100.0)
    return (percent, total_presence)


def _calculate_resistance_table(
    df: pd.DataFrame,
    year_df: pd.DataFrame,
    expanded_df: pd.DataFrame,
    resistance_targets: pd.DataFrame,
    *,
    average_targets: Optional[pd.DataFrame] = None,
    microbiome_targets: Optional[pd.DataFrame] = None,
    window_label: Optional[str] = None,
    expanded_label: Optional[str] = None,
    low_sample_threshold: float = 50.0,
) -> pd.DataFrame:

    columns = [
        "Bacteria",
        "Drug",
        RESISTANCE_SIM_COL,
        RESISTANCE_TARGET_COL,
        RESISTANCE_DELTA_COL,
        "Average resistant simulation",
        "Average resistant target",
        "Average resistant delta",
        "Microbiome simulation",
        "Infected person-days",
        "Resistant person-days",
        "Microbiome carrier-days",
        "Note",
    ]
    if resistance_targets is None or resistance_targets.empty:
        resistance_targets = pd.DataFrame(columns=["Bacteria", "drug", "target", "reason", "bacteria_slug", "drug_slug"])

    if average_targets is None or average_targets.empty:
        average_targets = pd.DataFrame(columns=["Bacteria", "drug", "target", "reason", "bacteria_slug", "drug_slug"])

    if microbiome_targets is None or microbiome_targets.empty:
        microbiome_targets = pd.DataFrame(columns=["Bacteria", "drug", "target", "reason", "bacteria_slug", "drug_slug"])

    if resistance_targets.empty and average_targets.empty and microbiome_targets.empty:
        return pd.DataFrame(columns=columns)

    bacteria_set, drug_set = _extract_bacteria_and_drugs(df)
    # Map canonical slug (used in benchmark targets) → raw slug (used in CSV column names).
    # Needed for organisms like p_stuartii whose internal simulation name differs from the
    # canonical display slug (providencia_stuartii) applied by _canonicalize_bacteria_slug.
    canonical_to_raw: Dict[str, str] = {
        _canonicalize_bacteria_slug(raw): raw for raw in bacteria_set
    }

    combo_display: Dict[Tuple[str, str], Tuple[str, str]] = {}
    # Keep eligibility separate from both the numeric value and the observation.
    # An excluded benchmark can be numeric, and an eligible prior can be zero.
    inclusion = {}
    for component, table in (("infection", resistance_targets), ("average", average_targets)):
        if "include_in_score" in table:
            column = RESISTANCE_INCLUDED[component]
            columns.append(column)
            included = table.loc[table["include_in_score"]]
            inclusion[column] = set(zip(included.bacteria_slug, included.drug_slug))
    prevalence_lookup: Dict[Tuple[str, str], Tuple[Optional[float], str]] = {}
    average_lookup: Dict[Tuple[str, str], Optional[float]] = {}
    microbiome_lookup: Dict[Tuple[str, str], Optional[float]] = {}

    def target_rows(table):
        # Each target row carries many provenance columns. Pull only fields
        # used here and avoid constructing a Series per pair and component.
        if not table.columns.is_unique or not {"bacteria_slug", "drug_slug"}.issubset(table.columns):
            for _, row in table.iterrows():
                yield row
            return
        fields = [name for name in ("bacteria_slug", "drug_slug", "Bacteria", "drug", "target", "reason")
                  if name in table]
        for values in table[fields].itertuples(index=False, name=None):
            yield dict(zip(fields, values))

    for row in target_rows(resistance_targets):
        key = (row["bacteria_slug"], row["drug_slug"])
        if key not in combo_display:
            combo_display[key] = (row.get("Bacteria", key[0]), row.get("drug", key[1]))
        prevalence_lookup[key] = (row.get("target"), str(row.get("reason") or ""))

    for row in target_rows(average_targets):
        key = (row["bacteria_slug"], row["drug_slug"])
        if key not in combo_display:
            combo_display[key] = (row.get("Bacteria", key[0]), row.get("drug", key[1]))
        average_lookup[key] = row.get("target")

    for row in target_rows(microbiome_targets):
        key = (row["bacteria_slug"], row["drug_slug"])
        if key not in combo_display:
            combo_display[key] = (row.get("Bacteria", key[0]), row.get("drug", key[1]))
        microbiome_lookup[key] = row.get("target")

    combo_keys: Set[Tuple[str, str]] = set(combo_display.keys()) | set(prevalence_lookup.keys()) | set(average_lookup.keys()) | set(microbiome_lookup.keys())

    # The roster comes from infection stocks. A missing stock would
    # otherwise disguise a pair with observations as an unsupported axis.
    for name in year_df.columns:
        for marker in ("_infected_with_any_r_positive_", "_sum_any_r_"):
            raw, found, drug = name.partition(marker)
            if found and raw not in bacteria_set and drug in drug_set:
                if (_canonicalize_bacteria_slug(raw), drug) in combo_keys:
                    raise ValueError(f"Full resistance observation missing {raw}_currently_infected")

    def _sort_key(item: Tuple[str, str]) -> Tuple[str, str]:
        display = combo_display.get(item, item)
        return (str(display[0]).lower(), str(display[1]).lower())

    records = []
    for b_slug, d_slug in sorted(combo_keys, key=_sort_key):
        if d_slug in TOPICAL_ONLY_DRUGS:
            continue
        bacteria_name, drug_name = combo_display.get((b_slug, d_slug), (b_slug.replace("_", " "), d_slug.replace("_", " ")))

        note_parts = []
        flags = {name: (b_slug, d_slug) in pairs for name, pairs in inclusion.items()}
        for component, column in RESISTANCE_INCLUDED.items():
            if column in flags and not flags[column]:
                note_parts.append(f"{component} target excluded")
        prevalence_target_raw, prevalence_reason = prevalence_lookup.get((b_slug, d_slug), (np.nan, ""))
        if prevalence_reason:
            note_parts.append(prevalence_reason)
        prevalence_target = (
            float(prevalence_target_raw * 100.0)
            if prevalence_target_raw is not None and not pd.isna(prevalence_target_raw)
            else np.nan
        )

        if not prevalence_reason and not np.isfinite(prevalence_target):
            note_parts.append("infection target unavailable")

        average_target_raw = average_lookup.get((b_slug, d_slug))
        average_target = (
            float(average_target_raw * 100.0)
            if average_target_raw is not None and not pd.isna(average_target_raw)
            else np.nan
        )

        # Microbiome resistance targets are not used for calibration because no
        # ground truth exists for the "any resistance in microbiome" metric the
        # simulation reports.  Microbiome sim values are shown for information only.
        microbiome_target_raw = microbiome_lookup.get((b_slug, d_slug))

        # Resolve to the raw slug used in CSV column names (handles organisms like
        # p_stuartii whose canonical slug differs from the simulation internal name).
        col_slug = canonical_to_raw.get(b_slug, b_slug)

        if b_slug not in canonical_to_raw or d_slug not in drug_set:
            note_parts.append("not modelled in simulation")
            records.append({
                **flags,
                "Bacteria": bacteria_name,
                "Drug": drug_name,
                RESISTANCE_SIM_COL: np.nan,
                RESISTANCE_TARGET_COL: prevalence_target,
                RESISTANCE_DELTA_COL: np.nan,
                "Average resistant simulation": np.nan,
                "Average resistant target": average_target,
                "Average resistant delta": np.nan,
                "Microbiome simulation": np.nan,
                "Infected person-days": np.nan,
                "Resistant person-days": np.nan,
                "Microbiome carrier-days": np.nan,
                "Note": "; ".join(note_parts) if note_parts else "",
            })
            continue

        infected_col = f"{col_slug}_currently_infected"
        sum_any_r_col = f"{col_slug}_sum_any_r_{d_slug}"
        positive_col = f"{col_slug}_infected_with_any_r_positive_{d_slug}"
        microbiome_positive_col = f"{col_slug}_microbiome_r_positive_{d_slug}"
        presence_col = f"{col_slug}_presence_microbiome"

        # Both axes were matched above. Missing observations must not
        # silently remove a represented pair from calibration.
        missing = [col for col in (infected_col, positive_col, sum_any_r_col) if col not in year_df]
        if missing:
            raise ValueError(f"Full resistance observation missing required fields: {missing}")

        def compute_with_fallback(compute_fn):
            def _unpack(result: Optional[Tuple[object, ...]]) -> Tuple[float, float, bool]:
                if result is None:
                    return (np.nan, 0.0, False)
                if not isinstance(result, tuple):
                    raise TypeError("statistic function must return tuple or None")
                if len(result) == 2:
                    return (float(result[0]), float(result[1]), False)
                if len(result) >= 3:
                    return (float(result[0]), float(result[1]), bool(result[2]))
                raise ValueError("unexpected statistics tuple shape")

            value = np.nan
            sample = 0.0
            used_expanded = False
            fallback_flag = False

            primary = compute_fn(year_df)
            primary_value, primary_sample, primary_fallback = _unpack(primary)
            if not np.isnan(primary_value):
                value, sample = primary_value, primary_sample
            fallback_flag |= primary_fallback

            needs_expanded = (np.isnan(value) or sample < low_sample_threshold) and not expanded_df.empty
            if needs_expanded and expanded_df is not year_df:
                expanded = compute_fn(expanded_df)
                expanded_value, expanded_sample, expanded_fallback = _unpack(expanded)
                fallback_flag |= expanded_fallback
                if not np.isnan(expanded_value) and (np.isnan(value) or expanded_sample > sample):
                    value, sample = expanded_value, expanded_sample
                    used_expanded = True

            return value, sample, used_expanded, fallback_flag

        # The snapshot uses one exact window for both metrics. Validate S01
        # and S63 once per pair, retaining the different masks and reductions.
        # Keep the independent fallback checks for distinct windows and for
        # ambiguous legacy names where the conditional stock key may differ.
        if (expanded_df is year_df and not year_df.empty
                and positive_col.partition("_infected_with_any_r_positive_")[0] == col_slug):
            infected, positive = _infection_counts(year_df, infected_col, positive_col)
            prevalence_simulation, total_infected = _prevalence_stats(infected, positive)
            prevalence_used_expanded = False
            average_simulation, total_resistant, _ = _conditional_stats(
                year_df, sum_any_r_col, positive_col, positive,
            )
        else:
            prevalence_simulation, total_infected, prevalence_used_expanded, _ = compute_with_fallback(
                lambda frame: _compute_resistance_stats(frame, infected_col, positive_col)
            )
            average_simulation, total_resistant, _, _ = compute_with_fallback(
                lambda frame: _compute_average_resistant_stats(frame, sum_any_r_col, positive_col)
            )

        microbiome_simulation = np.nan
        total_carriers = 0.0
        microbiome_used_expanded = False
        if presence_col in year_df.columns and microbiome_positive_col in year_df.columns:
            (
                microbiome_simulation,
                total_carriers,
                microbiome_used_expanded,
                _,
            ) = compute_with_fallback(
                lambda frame: _compute_microbiome_stats(frame, presence_col, microbiome_positive_col)
            )

        prevalence_note = False
        if np.isnan(prevalence_simulation) or total_infected == 0.0:
            prevalence_simulation = np.nan
            label = (expanded_label if prevalence_used_expanded else window_label) or "observation window"
            note_parts.append(f"no infections in {label}")
            prevalence_note = True
        else:
            if total_infected < low_sample_threshold:
                note_parts.append(f"low sample size (n={int(total_infected)})")
            if prevalence_used_expanded and expanded_label and expanded_label != window_label:
                note_parts.append(f"expanded window {expanded_label}")

        if not pd.isna(average_target) and (np.isnan(average_simulation) or total_resistant == 0.0):
            note_parts.append("no resistant infections for average metric")
        elif not np.isnan(average_simulation) and 0.0 < total_resistant < low_sample_threshold:
            note_parts.append(f"low resistant sample (n={int(total_resistant)})")

        if not np.isnan(microbiome_simulation) and 0.0 < total_carriers < low_sample_threshold:
            note_parts.append(f"low microbiome sample (n={int(total_carriers)})")

        prevalence_delta = _format_delta(prevalence_simulation, prevalence_target)
        if prevalence_note:
            prevalence_delta = np.nan

        average_delta = _format_delta(average_simulation, average_target)
        if np.isnan(average_simulation):
            average_delta = np.nan

        def _rounded_person_days(value: float) -> float:
            if not np.isfinite(value) or value <= 0.0:
                return np.nan
            return float(np.rint(value))

        infected_person_days = _rounded_person_days(total_infected)
        resistant_person_days = _rounded_person_days(total_resistant)
        microbiome_carrier_days = _rounded_person_days(total_carriers)

        records.append({
            **flags,
            "Bacteria": bacteria_name,
            "Drug": drug_name,
            RESISTANCE_SIM_COL: prevalence_simulation,
            RESISTANCE_TARGET_COL: prevalence_target,
            RESISTANCE_DELTA_COL: prevalence_delta,
            "Average resistant simulation": average_simulation,
            "Average resistant target": average_target,
            "Average resistant delta": average_delta,
            "Microbiome simulation": microbiome_simulation,
            "Infected person-days": infected_person_days,
            "Resistant person-days": resistant_person_days,
            "Microbiome carrier-days": microbiome_carrier_days,
            "Note": "; ".join(list(dict.fromkeys(note_parts))) if note_parts else "",
        })

    result = pd.DataFrame(records, columns=columns)
    result.sort_values(["Bacteria", "Drug"], inplace=True)
    return result.reset_index(drop=True)


def _calculate_resistance_incidence_locus_table(year_df: pd.DataFrame) -> pd.DataFrame:
    """Per-bacterium mean absolute difference between hospital and community resistance %
    across all applicable drugs.  Uses stock columns already written in full-calibration mode:
            - {b}_infected_with_any_r_positive_hospital_{d}
            - {b}_infected_with_any_r_positive_community_{d}
            - {b}_currently_infected_hospital_count / _community_count

        When bounded split-positive columns are unavailable, this falls back to the older
        sum-any-r columns. Flow-level headline percentages use the per-region newly infected
        columns as the primary denominator because those remain internally consistent in the
        full-calibration CSVs.
    """
    columns = [
        "Bacteria",
        "Total New Infections",
        "Mean |Hospital-Community| resistance gap (pp)",
        "Drugs compared",
        "Hospital any-R (%)",
        "Community any-R (%)",
        "Sim H:C ratio",
        "Target H:C ratio",
    ]
    if year_df.empty:
        return pd.DataFrame(columns=columns)


    sim_bacteria_set, drug_set = _extract_bacteria_and_drugs(year_df)
    canonical_sim_map: Dict[str, Set[str]] = {}
    for raw_slug in sim_bacteria_set:
        canonical = _canonicalize_bacteria_slug(raw_slug)
        canonical_sim_map.setdefault(canonical, set()).add(raw_slug)

    records = []

    for slug in sorted(canonical_sim_map.keys()):
        raw_slugs = canonical_sim_map[slug]
        display_name = BACTERIA_DISPLAY_NAME_OVERRIDES.get(slug, slug.replace("_", " "))

        total_newly_infected, total_newly_infected_hosp = _acquisition_totals(year_df, raw_slugs)
        hosp_any_r_flow = _acquisition_sum(
            year_df, raw_slugs, "with_any_r_hospital", "any_r_hospital"
        )
        comm_any_r_flow = _acquisition_sum(
            year_df, raw_slugs, "with_any_r_community", "any_r_community"
        )
        # {d_slug: (hospital_positive, community_positive)}
        drug_positive_totals: Dict[str, Tuple[float, float]] = {}
        # Fallback when split-positive columns are unavailable.
        # {d_slug: (sum_any_r_total, sum_any_r_hospital)}
        drug_fraction_totals: Dict[str, Tuple[float, float]] = {}

        for raw_slug in raw_slugs:
            for d_slug in drug_set:
                hosp_positive_col = f"{raw_slug}_infected_with_any_r_positive_hospital_{d_slug}"
                comm_positive_col = f"{raw_slug}_infected_with_any_r_positive_community_{d_slug}"
                if hosp_positive_col in year_df.columns and comm_positive_col in year_df.columns:
                    h = float(year_df[hosp_positive_col].sum(skipna=True))
                    c = float(year_df[comm_positive_col].sum(skipna=True))
                    prev = drug_positive_totals.get(d_slug, (0.0, 0.0))
                    drug_positive_totals[d_slug] = (prev[0] + h, prev[1] + c)
                    continue

                hosp_d_col = f"{raw_slug}_sum_any_r_hospital_{d_slug}"
                total_d_col = f"{raw_slug}_sum_any_r_{d_slug}"
                if hosp_d_col in year_df.columns and total_d_col in year_df.columns:
                    h = float(year_df[hosp_d_col].sum(skipna=True))
                    t = float(year_df[total_d_col].sum(skipna=True))
                    prev = drug_fraction_totals.get(d_slug, (0.0, 0.0))
                    drug_fraction_totals[d_slug] = (prev[0] + t, prev[1] + h)

        # Resistant-stock percentages need the matching infected stocks.
        # Acquisition shares describe flows and cannot substitute for stocks.
        hosp_n = sum(_observed_sum(year_df, f"{slug}_currently_infected_hospital_count") for slug in raw_slugs)
        comm_n = sum(_observed_sum(year_df, f"{slug}_currently_infected_community_count") for slug in raw_slugs)


        abs_diffs = []
        drug_keys = set(drug_positive_totals.keys()) | set(drug_fraction_totals.keys())
        for d_slug in drug_keys:
            if not (hosp_n > 0 and comm_n > 0):
                continue
            if d_slug in drug_positive_totals:
                h_sum, c_sum = drug_positive_totals[d_slug]
            else:
                t_sum, h_sum = drug_fraction_totals[d_slug]
                c_sum = t_sum - h_sum
            hp = h_sum / hosp_n * 100.0
            cp = c_sum / comm_n * 100.0
            if np.isfinite(hp) and np.isfinite(cp):
                abs_diffs.append(abs(hp - cp))

        mean_gap = float(np.mean(abs_diffs)) if abs_diffs else np.nan

        valid_flow_split = (
            total_newly_infected > 0
            and total_newly_infected_hosp >= 0
            and total_newly_infected_hosp <= total_newly_infected
        )
        comm_newly_infected = total_newly_infected - total_newly_infected_hosp if valid_flow_split else np.nan
        hosp_r_pct = (
            hosp_any_r_flow / total_newly_infected_hosp * 100.0
            if valid_flow_split and total_newly_infected_hosp > 0 else np.nan
        )
        comm_r_pct = (
            comm_any_r_flow / comm_newly_infected * 100.0
            if valid_flow_split and np.isfinite(comm_newly_infected) and comm_newly_infected > 0 else np.nan
        )

        sim_ratio = (
            hosp_r_pct / comm_r_pct
            if (np.isfinite(hosp_r_pct) and np.isfinite(comm_r_pct) and comm_r_pct > 0)
            else np.nan
        )
        target_ratio = _HOSP_COMM_R_RATIO_TARGETS.get(slug.replace("_", " "), np.nan)

        records.append({
            "Bacteria": display_name,
            "Total New Infections": total_newly_infected,
            "Mean |Hospital-Community| resistance gap (pp)": mean_gap,
            "Drugs compared": len(abs_diffs),
            "Hospital any-R (%)": hosp_r_pct,
            "Community any-R (%)": comm_r_pct,
            "Sim H:C ratio": sim_ratio,
            "Target H:C ratio": target_ratio,
        })

    return pd.DataFrame(records, columns=columns)


def _calculate_serious_resistance_locus_table(year_df: pd.DataFrame) -> pd.DataFrame:
    """Per-bacterium H:C resistance gap using only the clinically 'serious' drug(s).

    Instead of averaging across all drugs, this uses a single curated marker per
    organism (e.g. meropenem for Gram-negatives, flucloxacillin for staphylococci,
    vancomycin for enterococci).  Prefers hospital/community split resistant-stock columns
    when present so percentages remain bounded by 0-100 within the summary window.
    """
    columns = [
        "Bacteria",
        "Marker drug(s)",
        "Total New Infections",
        "Overall Serious-R (%)",
        "Hospital Serious-R (%)",
        "Community Serious-R (%)",
        "Sim H:C ratio",
        "Target H:C ratio",
    ]
    if year_df.empty:
        return pd.DataFrame(columns=columns)


    sim_bacteria_set, drug_set = _extract_bacteria_and_drugs(year_df)
    canonical_sim_map: Dict[str, Set[str]] = {}
    for raw_slug in sim_bacteria_set:
        canonical = _canonicalize_bacteria_slug(raw_slug)
        canonical_sim_map.setdefault(canonical, set()).add(raw_slug)

    records = []

    for slug in sorted(canonical_sim_map.keys()):
        display_name = BACTERIA_DISPLAY_NAME_OVERRIDES.get(slug, slug.replace("_", " "))
        serious_drugs = _SERIOUS_R_DRUGS.get(slug.replace("_", " "))
        if serious_drugs is None:
            continue

        raw_slugs = canonical_sim_map[slug]

        total_newly_infected, _ = _acquisition_totals(year_df, raw_slugs)
        drug_totals: Dict[str, Tuple[float, float]] = {}

        for raw_slug in raw_slugs:
            for d_slug in serious_drugs:
                if d_slug not in drug_set:
                    continue
                hosp_positive_col = f"{raw_slug}_infected_with_any_r_positive_hospital_{d_slug}"
                comm_positive_col = f"{raw_slug}_infected_with_any_r_positive_community_{d_slug}"
                if hosp_positive_col in year_df.columns and comm_positive_col in year_df.columns:
                    h = float(year_df[hosp_positive_col].sum(skipna=True))
                    c = float(year_df[comm_positive_col].sum(skipna=True))
                    prev = drug_totals.get(d_slug, (0.0, 0.0))
                    drug_totals[d_slug] = (prev[0] + h, prev[1] + c)
                    continue

                hosp_d_col = f"{raw_slug}_sum_any_r_hospital_{d_slug}"
                total_d_col = f"{raw_slug}_sum_any_r_{d_slug}"
                if hosp_d_col in year_df.columns and total_d_col in year_df.columns:
                    h = float(year_df[hosp_d_col].sum(skipna=True))
                    t = float(year_df[total_d_col].sum(skipna=True))
                    prev = drug_totals.get(d_slug, (0.0, 0.0))
                    drug_totals[d_slug] = (prev[0] + h, prev[1] + (t - h))

        # Resistant-stock percentages need the matching infected stocks.
        # Acquisition shares describe flows and cannot substitute for stocks.
        hosp_n = sum(_observed_sum(year_df, f"{slug}_currently_infected_hospital_count") for slug in raw_slugs)
        comm_n = sum(_observed_sum(year_df, f"{slug}_currently_infected_community_count") for slug in raw_slugs)


        hosp_r_vals = []
        comm_r_vals = []
        overall_r_vals = []
        for d_slug, (h_sum, c_sum) in drug_totals.items():
            if hosp_n > 0:
                hosp_r_vals.append(h_sum / hosp_n * 100.0)
            if comm_n > 0:
                comm_r_vals.append(c_sum / comm_n * 100.0)
            total_n = hosp_n + comm_n
            if total_n > 0:
                overall_r_vals.append((h_sum + c_sum) / total_n * 100.0)

        hosp_r_pct = float(np.mean(hosp_r_vals)) if hosp_r_vals else np.nan
        comm_r_pct = float(np.mean(comm_r_vals)) if comm_r_vals else np.nan
        overall_r_pct = float(np.mean(overall_r_vals)) if overall_r_vals else np.nan
        if np.isfinite(overall_r_pct):
            overall_r_pct = float(np.clip(overall_r_pct, 0.0, 100.0))
        if np.isfinite(hosp_r_pct):
            hosp_r_pct = float(np.clip(hosp_r_pct, 0.0, 100.0))
        if np.isfinite(comm_r_pct):
            comm_r_pct = float(np.clip(comm_r_pct, 0.0, 100.0))

        sim_ratio = (
            hosp_r_pct / comm_r_pct
            if (np.isfinite(hosp_r_pct) and np.isfinite(comm_r_pct) and comm_r_pct > 0)
            else np.nan
        )
        target_ratio = _HOSP_COMM_R_RATIO_TARGETS.get(slug.replace("_", " "), np.nan)

        records.append({
            "Bacteria": display_name,
            "Marker drug(s)": ", ".join(serious_drugs),
            "Total New Infections": total_newly_infected,
            "Overall Serious-R (%)": overall_r_pct,
            "Hospital Serious-R (%)": hosp_r_pct,
            "Community Serious-R (%)": comm_r_pct,
            "Sim H:C ratio": sim_ratio,
            "Target H:C ratio": target_ratio,
        })

    return pd.DataFrame(records, columns=columns)


def _calculate_bacteria_burden_table(
    year_df: pd.DataFrame,
    targets: CalibrationTargets,
    scale_factor: float,
    window_years: float,
) -> pd.DataFrame:
    columns = [
        "Bacteria",
        "Infection target (%)",
        "Infection simulation (%)",
        "Infections <5yr (%)",
        "Infections 65+ (%)",
        "Hospital Acquired (%)",
        "Hospital Acquired target (%)",
        "Carriage target (%)",
        "Carriage simulation (%)",
        "Microbiome Resistance Prevalence (%)",
        "Deaths target (millions)",
        "Deaths simulation (millions)",
        "Mortality <5yr (%)",
        "Mortality 65+ (%)",
        "Mortality Hospital Acquired (%)",
    ]

    if year_df.empty:
        return pd.DataFrame(columns=columns)

    population_series = year_df.get("total_population")
    if population_series is None or population_series.empty:
        return pd.DataFrame(columns=columns)

    avg_population = float(population_series.mean(skipna=True))
    if not np.isfinite(avg_population) or avg_population <= 0:
        return pd.DataFrame(columns=columns)

    world_population = targets.world_population if (targets.world_population and targets.world_population > 0) else None
    annualization_factor = window_years if np.isfinite(window_years) and window_years > 0 else 1.0

    incidence_targets_df = _load_bacteria_metric_values(
        targets.infection_incidence_path, "annual_infection_proportion", references=targets.references
    )
    carriage_targets_df = _load_bacteria_metric_values(
        targets.microbiome_carriage_path, "carriage_proportion", references=targets.references
    )
    deaths_targets_df = _load_bacteria_metric_values(
        targets.deaths_by_bacteria_path, "annual_deaths_millions", references=targets.references
    )

    def _build_target_map(df: pd.DataFrame) -> Dict[str, float]:
        mapping: Dict[str, float] = {}
        for _, row in df.iterrows():
            slug = _canonicalize_bacteria_slug(str(row.get("bacteria_slug", "")))
            value = row.get("value")
            if pd.isna(value):
                continue
            if slug not in mapping:
                mapping[slug] = float(value)
        return mapping

    incidence_target_map = _build_target_map(incidence_targets_df)
    carriage_target_map = _build_target_map(carriage_targets_df)
    deaths_target_map = _build_target_map(deaths_targets_df)

    name_map: Dict[str, str] = {}
    for df_source in (incidence_targets_df, carriage_targets_df, deaths_targets_df):
        for _, row in df_source.iterrows():
            slug = _canonicalize_bacteria_slug(str(row.get("bacteria_slug", "")))
            display = str(row.get("Bacteria", slug.replace("_", " ")))
            display = BACTERIA_DISPLAY_NAME_OVERRIDES.get(slug, display)
            if slug and slug not in name_map:
                name_map[slug] = display

    sim_bacteria_set, _ = _extract_bacteria_and_drugs(year_df)
    canonical_sim_map: Dict[str, Set[str]] = {}
    for raw_slug in sim_bacteria_set:
        canonical = _canonicalize_bacteria_slug(raw_slug)
        canonical_sim_map.setdefault(canonical, set()).add(raw_slug)

    combo_slugs: Set[str] = set(canonical_sim_map.keys())
    combo_slugs.update(incidence_target_map.keys())
    combo_slugs.update(carriage_target_map.keys())
    combo_slugs.update(deaths_target_map.keys())

    combo_slugs -= INFECTION_DEATH_EXCLUDED_BACTERIA_SLUGS
    if not combo_slugs:
        return pd.DataFrame(columns=columns)

    def slug_display(slug: str) -> str:
        if slug in BACTERIA_DISPLAY_NAME_OVERRIDES:
            return BACTERIA_DISPLAY_NAME_OVERRIDES[slug]
        return name_map.get(slug, slug.replace("_", " "))

    records = []
    for slug in sorted(combo_slugs, key=lambda item: slug_display(item).lower()):
        display_name = slug_display(slug)

        if slug == "total":
            # Simulation writes a polymicrobial total that includes background and double counts
            # per-bacteria deaths for individuals carrying multiple pathogens. Omit this row and
            # explain the discrepancy in the summary text instead of surfacing a misleading value.
            continue

        infection_target_pct = float(incidence_target_map[slug] * 100.0) if slug in incidence_target_map else np.nan
        carriage_target_pct = float(carriage_target_map[slug] * 100.0) if slug in carriage_target_map else np.nan
        deaths_target_millions = float(deaths_target_map[slug]) if slug in deaths_target_map else np.nan

        raw_slugs = canonical_sim_map.get(slug, {slug})

        infection_sim_pct = np.nan
        hospital_acquired_pct = np.nan
        total_infections, total_hospital_infections = _acquisition_totals(year_df, raw_slugs)
        total_inf_under_5 = _acquisition_sum(year_df, raw_slugs, "under_5", "under_5")
        total_inf_over_65 = _acquisition_sum(year_df, raw_slugs, "over_65", "over_65")
        if np.isfinite(total_infections) and avg_population > 0:
            infection_sim_pct = (total_infections / annualization_factor) / avg_population * 100.0
        inf_under_5_pct = np.nan
        inf_over_65_pct = np.nan
        if total_infections > 0:
            if total_hospital_infections <= total_infections:
                hospital_acquired_pct = (total_hospital_infections / total_infections) * 100.0
            inf_under_5_pct = (total_inf_under_5 / total_infections) * 100.0
            inf_over_65_pct = (total_inf_over_65 / total_infections) * 100.0

        carriage_sim_pct = np.nan
        microbiome_res_pct = np.nan
        total_carriers = 0.0
        total_res_carriers = 0.0
        carriers_found = False
        for raw_slug in raw_slugs:
            presence_col = f"{raw_slug}_presence_microbiome"
            res_presence_col = f"{raw_slug}_presence_microbiome_resistant"
            if presence_col in year_df.columns:
                total_carriers += float(year_df[presence_col].mean(skipna=True))
                carriers_found = True
            if res_presence_col in year_df.columns:
                total_res_carriers += float(year_df[res_presence_col].mean(skipna=True))
        
        if carriers_found and avg_population > 0:
            carriage_sim_pct = total_carriers / avg_population * 100.0
            
        if carriers_found and total_carriers > 0:
            microbiome_res_pct = (total_res_carriers / total_carriers) * 100.0

        deaths_sim_millions = np.nan
        total_deaths = 0.0
        total_deaths_under_5 = 0.0
        total_deaths_over_65 = 0.0
        deaths_found = False
        for raw_slug in raw_slugs:
            deaths_col = f"{raw_slug}_deaths"
            if deaths_col in year_df.columns:
                total_deaths += float(year_df[deaths_col].sum(skipna=True))
                deaths_found = True
            
            under_5_col = f"{raw_slug}_deaths_under_5"
            if under_5_col in year_df.columns:
                total_deaths_under_5 += float(year_df[under_5_col].sum(skipna=True))
            
            over_65_col = f"{raw_slug}_deaths_over_65"
            if over_65_col in year_df.columns:
                total_deaths_over_65 += float(year_df[over_65_col].sum(skipna=True))
                
        if deaths_found and world_population and scale_factor and np.isfinite(scale_factor):
            deaths_sim_millions = (
                (total_deaths / annualization_factor) * scale_factor / 1_000_000.0
            )

        mortality_ha_pct = np.nan
        mortality_under_5_pct = np.nan
        mortality_over_65_pct = np.nan
        total_ha_deaths = 0.0
        total_ca_deaths = 0.0
        
        ha_res_pct = np.nan
        total_ha_res = 0.0
        total_ca_res = 0.0

        for raw_slug in raw_slugs:
            ha_col = f"{raw_slug}_deaths_hospital_acquired"
            ca_col = f"{raw_slug}_deaths_community_acquired"
            if ha_col in year_df.columns:
                total_ha_deaths += float(year_df[ha_col].sum(skipna=True))
            if ca_col in year_df.columns:
                total_ca_deaths += float(year_df[ca_col].sum(skipna=True))
                
            ha_res_col = f"{raw_slug}_resistant_infected_hospital_count"
            ca_res_col = f"{raw_slug}_resistant_infected_community_count"
            if ha_res_col in year_df.columns:
                total_ha_res += float(year_df[ha_res_col].sum(skipna=True))
            if ca_res_col in year_df.columns:
                total_ca_res += float(year_df[ca_res_col].sum(skipna=True))

        total_acquired_deaths = total_ha_deaths + total_ca_deaths
        if total_acquired_deaths > 0:
            mortality_ha_pct = (total_ha_deaths / total_acquired_deaths) * 100.0
            
        if total_deaths > 0:
            mortality_under_5_pct = (total_deaths_under_5 / total_deaths) * 100.0
            mortality_over_65_pct = (total_deaths_over_65 / total_deaths) * 100.0

        total_acquired_res = total_ha_res + total_ca_res
        if total_acquired_res > 0:
            ha_res_pct = (total_ha_res / total_acquired_res) * 100.0

        if slug in sti_treatment.ORGANISMS:
            # The established infection is already counted, including quiet days.
            # The old carriage references are not independent observations.
            carriage_target_pct = carriage_sim_pct = microbiome_res_pct = np.nan
            deaths_target_millions = np.nan
            if slug == "mycoplasma_genitalium":
                infection_target_pct = np.nan
        records.append({
            "Bacteria": display_name,
            "Infection target (%)": infection_target_pct,
            "Infection simulation (%)": infection_sim_pct,
            "Infections <5yr (%)": inf_under_5_pct,
            "Infections 65+ (%)": inf_over_65_pct,
            "Hospital Acquired (%)": hospital_acquired_pct,
            "Hospital Acquired target (%)": _HA_PCT_TARGETS.get(display_name.lower(), np.nan),
            "Carriage target (%)": carriage_target_pct,
            "Carriage simulation (%)": carriage_sim_pct,
            "Microbiome Resistance Prevalence (%)": microbiome_res_pct,
            "Deaths target (millions)": deaths_target_millions,
            "Deaths simulation (millions)": deaths_sim_millions,
            "Mortality <5yr (%)": mortality_under_5_pct,
            "Mortality 65+ (%)": mortality_over_65_pct,
            "Mortality Hospital Acquired (%)": mortality_ha_pct,
        })

    return pd.DataFrame(records, columns=columns)


def _calculate_metric_fit_summary(
    bacteria_burden_df: pd.DataFrame,
    target_column: str,
    simulation_column: str,
) -> Dict[str, Optional[float]]:
    summary: Dict[str, Optional[float]] = {
        "mean_abs_diff": None,
        "mean_rel_diff": None,
        "mean_log_abs_ratio": None,
        "count_abs": 0,
        "count_rel": 0,
        "count_log": 0,
        "log_zero_replacements": 0,
    }

    if bacteria_burden_df is None or bacteria_burden_df.empty:
        return summary

    target_series = bacteria_burden_df.get(target_column)
    sim_series = bacteria_burden_df.get(simulation_column)
    if target_series is None or sim_series is None:
        return summary

    target_numeric = pd.to_numeric(target_series, errors="coerce")
    sim_numeric = pd.to_numeric(sim_series, errors="coerce")

    valid_mask = target_numeric.notna() & sim_numeric.notna()
    if not valid_mask.any():
        return summary

    filtered_target = target_numeric[valid_mask]
    filtered_sim = sim_numeric[valid_mask]
    abs_diffs = (filtered_sim - filtered_target).abs()

    if not abs_diffs.empty:
        summary["mean_abs_diff"] = float(abs_diffs.mean(skipna=True))
        summary["count_abs"] = int(abs_diffs.count())

        rel_mask = filtered_target > 0
        if rel_mask.any():
            rel_diffs = abs_diffs[rel_mask] / filtered_target[rel_mask]
            if not rel_diffs.empty:
                summary["mean_rel_diff"] = float(rel_diffs.mean(skipna=True))
                summary["count_rel"] = int(rel_diffs.count())

        filtered_sim_log = filtered_sim.astype(float).copy()
        zero_mask = filtered_sim_log <= 0
        if zero_mask.any():
            filtered_sim_log.loc[zero_mask] = LOG_RATIO_FLOOR_VALUE
            summary["log_zero_replacements"] = int(zero_mask.sum())

        log_mask = (filtered_target > 0) & (filtered_sim_log > 0)
        if log_mask.any():
            ratios = filtered_sim_log[log_mask] / filtered_target[log_mask]
            log_abs = np.abs(np.log(ratios))
            if not log_abs.empty:
                summary["mean_log_abs_ratio"] = float(log_abs.mean(skipna=True))
                summary["count_log"] = int(log_abs.count())

    return summary


def _write_resistance_locus_fit_summary(handle, locus_df: pd.DataFrame) -> None:
    """Write a compact fit summary for the hospital:community resistance ratio."""
    sim_col = "Sim H:C ratio"
    target_col = "Target H:C ratio"
    infections_col = "Total New Infections"
    bacteria_col = "Bacteria"

    valid_rows = []
    for _, row in locus_df.iterrows():
        sr = row.get(sim_col)
        tr = row.get(target_col)
        ni = row.get(infections_col, 0.0)
        if (
            sr is not None and tr is not None
            and np.isfinite(sr) and np.isfinite(tr)
            and sr > 0 and tr > 0 and ni > 0
        ):
            valid_rows.append((row.get(bacteria_col, ""), sr, tr, float(ni)))

    if not valid_rows:
        handle.write("\nResistance Locus Fit Summary\n- No bacteria with valid H:C ratios to compare.\n")
        return

    log_dists = [abs(np.log(sr / tr)) for _, sr, tr, _ in valid_rows]
    weights = [ni for _, _, _, ni in valid_rows]
    total_w = sum(weights)
    weighted_mean_log = sum(d * w for d, w in zip(log_dists, weights)) / total_w if total_w > 0 else 0.0
    unweighted_mean_log = float(np.mean(log_dists))

    handle.write(f"\nResistance Locus Fit Summary (H:C ratio)\n")
    handle.write(f"- Bacteria with valid sim & target H:C ratios: {len(valid_rows)}\n")
    handle.write(f"- Mean |ln(sim/target)|, infection-weighted: {weighted_mean_log:.4f}\n")
    handle.write(f"- Mean |ln(sim/target)|, unweighted: {unweighted_mean_log:.4f}\n")
    handle.write(f"  (0.0 = perfect, 0.69 = off by 2×, 1.10 = off by 3×)\n")


def _write_metric_fit_summary(
    handle,
    label: str,
    bacteria_burden_df: pd.DataFrame,
    target_column: str,
    simulation_column: str,
    abs_units: str,
    rel_units: str,
) -> None:
    summary = _calculate_metric_fit_summary(bacteria_burden_df, target_column, simulation_column)
    handle.write(f"{label}\n")
    mean_abs = summary.get("mean_abs_diff")
    count_abs = summary.get("count_abs", 0)
    if mean_abs is not None and count_abs:
        handle.write(
            f"- Mean |simulation - target|: {mean_abs:,.4f} {abs_units} across {count_abs} bacteria.\n"
        )
    else:
        handle.write(
            "- Insufficient overlapping bacteria with both simulation and target values.\n"
        )

    mean_log_abs = summary.get("mean_log_abs_ratio")
    count_log = summary.get("count_log", 0)
    if mean_log_abs is not None and count_log:
        note = ""
        zero_replacements = summary.get("log_zero_replacements", 0)
        if zero_replacements:
            plural = "s" if zero_replacements != 1 else ""
            note = (
                f" (floored {zero_replacements} zero simulation value{plural} to"
                f" {LOG_RATIO_FLOOR_VALUE:.3f} to allow log ratio)"
            )
        handle.write(
            "- Mean |log(sim/target)|: "
            f"{mean_log_abs:,.4f} (natural log, unitless) across {count_log} bacteria{note}.\n"
        )
    else:
        handle.write("- log-ratio metric unavailable (requires positive simulation and target).\n")
    handle.write("\n")


def _parse_numeric_range(value: object) -> Tuple[Optional[float], Optional[float]]:
    if value is None:
        return None, None
    if isinstance(value, (int, float)):
        num = float(value)
        return num, num

    text = str(value)
    if not text:
        return None, None

    matches = re.findall(r"[\d.,]+", text)
    if not matches:
        return None, None

    numbers = []
    for match in matches:
        cleaned = match.replace(",", "")
        try:
            numbers.append(float(cleaned))
        except ValueError:
            continue

    if not numbers:
        return None, None

    if len(numbers) == 1:
        value = numbers[0]
        return value, value

    return min(numbers), max(numbers)


def _format_range(min_value: Optional[float], max_value: Optional[float]) -> Optional[str]:
    if min_value is None and max_value is None:
        return None
    if min_value is None:
        return f"<= {max_value:.2f}"
    if max_value is None:
        return f">= {min_value:.2f}"
    if abs(min_value - max_value) < 1e-9:
        return f"{min_value:.2f}"
    return f"{min_value:.2f}-{max_value:.2f}"


def _calculate_microbiome_resistance_table(
    year_df: pd.DataFrame,
    microbiome_cfg: Optional[Dict[str, object]],
) -> pd.DataFrame:
    empty_columns = ["Metric", "Simulation", "Unit"]
    if not microbiome_cfg or year_df.empty:
        return pd.DataFrame(columns=empty_columns)

    total_population = year_df.get("total_population")
    if total_population is None or total_population.empty:
        return pd.DataFrame(columns=empty_columns)

    population = total_population.to_numpy(dtype=float)
    population = np.where(population <= 0, np.nan, population)

    resistant_cols = [col for col in year_df.columns if col.endswith("_presence_microbiome_resistant")]
    if not resistant_cols:
        return pd.DataFrame(columns=empty_columns)

    # Calculate P(at least one resistant bacterium) = 1 - P(none resistant) = 1 - ∏(1 - P_i)
    # NOTE: This assumes independence between carriage of different resistant species.
    # If resistances are positively correlated (e.g., same person carries multiple resistant
    # species due to shared antibiotic exposure), this slightly overestimates "any resistant".
    # Independence is the standard assumption when correlation structure is unknown.
    prob_none = np.ones(len(year_df), dtype=float)
    for resistant_col in resistant_cols:
        resistant_series = year_df[resistant_col].astype(float)
        numerator = resistant_series.to_numpy(dtype=float)
        share = np.divide(
            numerator,
            population,
            out=np.zeros_like(numerator, dtype=float),
            where=~np.isnan(population),
        )
        share = np.nan_to_num(share, nan=0.0)
        share = np.clip(share, 0.0, 1.0)
        prob_none *= (1.0 - share)

    any_resistant = 1.0 - prob_none
    sim_percent = float(np.nanmean(any_resistant) * 100.0)

    row = {
        "Metric": microbiome_cfg.get("label", "Population with resistant microbiome (%)"),
        "Simulation": sim_percent,
        "Unit": microbiome_cfg.get("unit", "percent"),
    }

    return pd.DataFrame([row])


def _load_drug_class_target_details(
    path: Optional[Path], *, references: Optional[ReportInputs] = None,
) -> Dict[str, Dict[str, Tuple[Optional[float], Optional[float]]]]:
    df = _reference_frame(path, references)
    if df.empty:
        return {}

    class_col = df.columns[0]
    percent_col = next((col for col in df.columns if "%" in str(col)), df.columns[-2] if len(df.columns) >= 3 else df.columns[-1])
    users_col = df.columns[-1]

    details: Dict[str, Dict[str, Tuple[Optional[float], Optional[float]]]] = {}
    for _, row in df.iterrows():
        class_name = str(row.get(class_col, "")).strip()
        if not class_name or class_name.lower().startswith("total"):
            continue

        percent_range = _parse_numeric_range(row.get(percent_col))
        people_range = _parse_numeric_range(row.get(users_col))

        details[class_name] = {
            "percent_range": percent_range,
            "people_range": people_range,
        }

    return details


def _load_drug_class_history_targets(
    path: Optional[Path], *, references: Optional[ReportInputs] = None,
) -> Dict[str, Dict[int, float]]:
    df = _reference_frame(path, references)
    if df.empty:
        return {}

    history_targets: Dict[str, Dict[int, float]] = {}
    for _, row in df.iterrows():
        class_name = str(row.get(df.columns[0], "")).strip()
        if not class_name:
            continue

        year_values: Dict[int, float] = {}
        for column in df.columns[1:]:
            match = re.search(r"(19|20)\d{2}", str(column))
            if not match:
                continue
            year = int(match.group(0))
            value = row.get(column)
            if pd.isna(value):
                continue
            try:
                year_values[year] = float(value)
            except (TypeError, ValueError):
                continue

        if year_values:
            history_targets[class_name] = year_values

    return history_targets


def _mean_current_drug_days(
    frame: pd.DataFrame,
    drugs: Iterable[str],
) -> Tuple[float, List[str]]:
    """Return mean active drug exposures per day for a configured drug list."""

    running_total = 0.0
    included: List[str] = []
    seen: Set[str] = set()

    for slug in drugs:
        if not isinstance(slug, str):
            continue
        normalized_slug = slug.strip()
        if not normalized_slug or normalized_slug in seen:
            continue
        seen.add(normalized_slug)

        col_name = f"{normalized_slug}_currently_on_drug"
        if col_name not in frame.columns:
            continue
        mean_value = _safe_mean(frame[col_name])
        if mean_value is None:
            continue
        running_total += float(mean_value)
        included.append(normalized_slug)

    return running_total, included


def _total_configured_drug_days(
    frame: pd.DataFrame,
    classes: Iterable[Dict[str, object]],
) -> Optional[float]:
    """Return mean daily active drug exposures across all configured classes."""

    if frame.empty:
        return None

    running_total = 0.0
    found = False
    seen: Set[str] = set()

    for class_entry in classes:
        if not isinstance(class_entry, dict):
            continue
        drug_list = class_entry.get("drugs", [])
        if not isinstance(drug_list, Iterable):
            continue

        for slug in drug_list:
            if not isinstance(slug, str):
                continue
            normalized_slug = slug.strip()
            if not normalized_slug or normalized_slug in seen:
                continue
            seen.add(normalized_slug)

            col_name = f"{normalized_slug}_currently_on_drug"
            if col_name not in frame.columns:
                continue
            mean_value = _safe_mean(frame[col_name])
            if mean_value is None:
                continue
            running_total += float(mean_value)
            found = True

    return running_total if found and running_total > 0 else None


def _calculate_drug_class_table(
    year_df: pd.DataFrame,
    drug_cfg: Optional[Dict[str, object]],
    scale_factor: float,
    *,
    references: Optional[ReportInputs] = None,
) -> pd.DataFrame:
    if not drug_cfg or year_df.empty:
        return pd.DataFrame(columns=DRUG_CLASS_TABLE_COLUMNS)

    classes = drug_cfg.get("classes", [])
    if not isinstance(classes, Iterable):
        return pd.DataFrame(columns=DRUG_CLASS_TABLE_COLUMNS)

    target_details = _load_drug_class_target_details(drug_cfg.get("path"), references=references)
    total_drug_days = _total_configured_drug_days(year_df, classes)
    records = []

    for class_entry in classes:
        if not isinstance(class_entry, dict):
            continue

        label = class_entry.get("label") or class_entry.get("name")
        drug_list = class_entry.get("drugs", [])
        if not label or not drug_list:
            continue

        running_total, included = _mean_current_drug_days(year_df, drug_list)

        share_percent: Optional[float] = None
        if included and total_drug_days and total_drug_days > 0:
            share = running_total / total_drug_days
            share_percent = share * 100.0
        elif included and total_drug_days is None:
            share_percent = None

        target_info = target_details.get(class_entry.get("name"), {})
        percent_min, percent_max = target_info.get("percent_range", (None, None))
        percent_mid = None
        if percent_min is not None and percent_max is not None:
            percent_mid = (percent_min + percent_max) / 2.0

        delta_percent = _format_delta(share_percent, percent_mid)

        estimated_users = None
        if included:
            scaled_running_total = running_total * scale_factor
            estimated_users = scaled_running_total / 1e6

        people_min, people_max = target_info.get("people_range", (None, None))
        people_mid = None
        if people_min is not None and people_max is not None:
            people_mid = (people_min + people_max) / 2.0

        delta_users = _format_delta(estimated_users, people_mid)

        records.append({
            "Class": label,
            "Share (%)": share_percent,
            "Target min (%)": percent_min,
            "Target max (%)": percent_max,
            "Delta vs mid (%)": delta_percent,
            "Estimated users (millions)": estimated_users,
            "Target users min (millions)": people_min,
            "Target users max (millions)": people_max,
            "Delta vs mid users": delta_users,
            "Included drugs": ", ".join(included) if included else "",
        })

    # Calculate residual "Other" category if shares don't sum to 100
    if records and total_drug_days and total_drug_days > 0:
        total_share_sum = sum((r["Share (%)"] or 0.0) for r in records)
        
        # If we are missing a significant chunk (>0.1%), add an "Other / Unspecified" row
        if total_share_sum < 99.9:
            residual_share = 100.0 - total_share_sum
            residual_users = None
            
            # Calculate residual users based on the share of the total
            if scale_factor:
                 # Re-derive total users from the first record or calculate directly
                 # total_users_est = total_on_drug * scale_factor / 1e6
                 # residual_users = total_users_est * (residual_share / 100.0)
                 residual_users = (total_drug_days * scale_factor / 1e6) * (residual_share / 100.0)

            records.append({
                "Class": DEFAULT_DRUG_CLASS_LABEL,
                "Share (%)": residual_share,
                "Target min (%)": None,
                "Target max (%)": None,
                "Delta vs mid (%)": None,
                "Estimated users (millions)": residual_users,
                "Target users min (millions)": None,
                "Target users max (millions)": None,
                "Delta vs mid users": None,
                "Included drugs": "All drugs not listed above",
            })

    if not records:
        return pd.DataFrame(columns=DRUG_CLASS_TABLE_COLUMNS)

    return pd.DataFrame(records, columns=DRUG_CLASS_TABLE_COLUMNS)


def _calculate_drug_class_history_table(
    df: pd.DataFrame,
    calendar_year: pd.Series,
    drug_cfg: Optional[Dict[str, object]],
    *,
    simulation_start_year: int = 1930,
    references: Optional[ReportInputs] = None,
) -> pd.DataFrame:
    if df.empty or calendar_year.empty or not isinstance(drug_cfg, dict):
        return pd.DataFrame()

    history_cfg = drug_cfg.get("history")
    if not isinstance(history_cfg, dict):
        return pd.DataFrame()

    raw_years = history_cfg.get("years", [])
    years: List[int] = []
    for value in raw_years:
        try:
            year = int(value)
        except (TypeError, ValueError):
            continue
        if year not in years:
            years.append(year)

    if not years:
        return pd.DataFrame()

    classes = drug_cfg.get("classes", [])
    if not isinstance(classes, Iterable):
        return pd.DataFrame()

    history_targets = _load_drug_class_history_targets(history_cfg.get("share_path"), references=references)
    window_years_before = max(0, int(history_cfg.get("window_years_before", 0)))
    window_years_after = max(0, int(history_cfg.get("window_years_after", 0)))

    # Keep the full time axis and run identity for each window check. The
    # history calculations read only daily columns with this suffix.
    df = df.loc[:, [
        isinstance(name, str) and (name in ("time_step", "run_id") or name.endswith("_currently_on_drug"))
        for name in df.columns
    ]]

    year_frames: Dict[int, pd.DataFrame] = {}
    total_drug_days_by_year: Dict[int, Optional[float]] = {}
    for year in years:
        year_frame = _ensure_year_slice(
            df,
            calendar_year,
            year,
            window_years_before=window_years_before,
            window_years_after=window_years_after,
        )
        try:
            _validate_calibration_window(
                year_frame,
                year,
                simulation_start_year=simulation_start_year,
                window_years_before=window_years_before,
                window_years_after=window_years_after,
            )
        except CalibrationWindowError:
            # Historical comparisons are optional. Retain configured targets,
            # while an absent or partial simulated period has no share value.
            year_frame = df.iloc[0:0]
        year_frames[year] = year_frame
        total_drug_days_by_year[year] = _total_configured_drug_days(year_frame, classes)

    def _compute_share(frame: pd.DataFrame, total_drug_days: Optional[float], drugs: Iterable[str]) -> float:
        if frame is None or frame.empty or total_drug_days is None or total_drug_days <= 0:
            return np.nan
        running_total, included = _mean_current_drug_days(frame, drugs)
        if not included:
            return np.nan
        share = running_total / total_drug_days
        return float(share * 100.0) if np.isfinite(share) else np.nan

    columns: List[str] = ["Class"]
    for year in years:
        columns.append(f"Share {year} (%)")
        columns.append(f"Target {year} (%)")

    records: List[Dict[str, object]] = []
    for class_entry in classes:
        if not isinstance(class_entry, dict):
            continue

        label = class_entry.get("label") or class_entry.get("name")
        drug_list = class_entry.get("drugs", [])
        if not label or not isinstance(drug_list, Iterable):
            continue

        target_candidates = [
            str(class_entry.get("name") or "").strip(),
            str(class_entry.get("label") or "").strip(),
        ]
        target_candidates = [candidate for candidate in target_candidates if candidate]

        target_map: Dict[int, float] = {}
        found_target = False
        for candidate in target_candidates:
            if candidate in history_targets:
                target_map = history_targets[candidate]
                found_target = True
                break
        
        if not found_target:
             print(f"[WARNING] No history targets found for class '{label}'. Candidates: {target_candidates}")

        row: Dict[str, object] = {"Class": label}
        for year in years:
            share_value = _compute_share(year_frames.get(year), total_drug_days_by_year.get(year), drug_list)
            target_value = target_map.get(year) if target_map else np.nan
            row[f"Share {year} (%)"] = share_value
            row[f"Target {year} (%)"] = target_value

        records.append(row)

    if not records:
        return pd.DataFrame(columns=columns)

    return pd.DataFrame(records, columns=columns)


def _build_drug_class_lookup(
    drug_cfg: Optional[Dict[str, object]],
) -> Dict[str, Tuple[int, str]]:
    lookup: Dict[str, Tuple[int, str]] = {}

    for order, (label, slugs) in enumerate(CROSS_RESISTANCE_CLASS_OVERRIDES):
        for slug in slugs:
            normalized = _normalize_drug_slug(slug)
            if not normalized:
                continue
            lookup.setdefault(normalized, (order, label))

    if not isinstance(drug_cfg, dict):
        return lookup

    classes = drug_cfg.get("classes", [])
    if not isinstance(classes, Iterable):
        return lookup

    order_offset = len(CROSS_RESISTANCE_CLASS_OVERRIDES)

    for rel_order, entry in enumerate(classes):
        if not isinstance(entry, dict):
            continue
        label = entry.get("label") or entry.get("name")
        drugs = entry.get("drugs", [])
        if not label or not isinstance(drugs, Iterable):
            continue
        order = order_offset + rel_order
        for slug in drugs:
            if not isinstance(slug, str):
                continue
            normalized = _normalize_drug_slug(slug)
            lookup.setdefault(normalized, (order, label))

    return lookup


def _filter_resistance_rows_for_fit(
    resistance_df: pd.DataFrame, component: str = "infection",
) -> pd.DataFrame:
    """Apply the component's review decisions and the run's observation availability."""
    if resistance_df.empty or "Note" not in resistance_df:
        return pd.DataFrame()

    column = RESISTANCE_INCLUDED[component]
    if column in resistance_df:
        available = ~resistance_df["Note"].str.contains("no infections|not modelled", case=False, na=False)
        return resistance_df.loc[resistance_df[column] & available].copy()

    # Standalone helpers also accept older, unversioned frames without flags.
    filtered = resistance_df.copy()

    # Exclude rifampicin (TB-specific drug)
    if "Drug" in filtered:
        drug_series = filtered["Drug"].astype(str).str.lower()
        filtered = filtered[~drug_series.str.contains("rifampicin", na=False)]

    # Exclude MDR-TB bacteria (has guaranteed rifampicin resistance)
    # Exclude Listeria monocytogenes (too few infections for reliable resistance stats)
    if "Bacteria" in filtered:
        bacteria_series = filtered["Bacteria"].astype(str).str.lower()
        filtered = filtered[
            ~bacteria_series.str.contains("tuberculosis", na=False)
            & ~bacteria_series.str.contains("listeria", na=False)
        ]

    note_series = filtered["Note"].astype(str)
    for phrase in ("negligible potency", "no infections", "not modelled"):
        note_series = filtered["Note"].astype(str)
        filtered = filtered[~note_series.str.contains(phrase, case=False, na=False)]
    return filtered


def _compute_resistance_component_stats(
    resistance_df: pd.DataFrame,
) -> Tuple[Dict[str, Dict[str, Optional[float]]], pd.DataFrame]:
    columns = [
        "Component",
        "Simulation mean (%)",
        "Target mean (%)",
        "Mean |Δ| (pp)",
        # Variance-stabilising metric: mean |sqrt(sim%) - sqrt(target%)| on the 0-100
        # percentage scale. Compresses high-prevalence differences and amplifies low-
        # prevalence ones — a 5→20 pp gap at low resistance counts ~2.7× more than the
        # same 15 pp gap at 75→90%, reflecting the greater epidemiological significance
        # of emerging resistance at low baseline levels.
        "Mean |Δ√%|",
        "Combinations counted",
    ]
    if resistance_df.empty:
        return {}, pd.DataFrame(columns=columns)

    component_config = [
        (
            "infection",
            "Infection resistance",
            RESISTANCE_SIM_COL,
            RESISTANCE_TARGET_COL,
        ),
        (
            "average",
            "Resistant level (among positives)",
            "Average resistant simulation",
            "Average resistant target",
        ),
    ]

    component_lookup: Dict[str, Dict[str, Optional[float]]] = {}
    rows = []

    for key, label, sim_col, target_col in component_config:
        eligible = _filter_resistance_rows_for_fit(resistance_df, key)
        if sim_col not in eligible.columns or target_col not in eligible.columns:
            component_lookup[key] = {"abs_delta": None, "sqrt_abs_delta": None}
            rows.append({
                "Component": label,
                "Simulation mean (%)": np.nan,
                "Target mean (%)": np.nan,
                "Mean |Δ| (pp)": np.nan,
                "Mean |Δ√%|": np.nan,
                "Combinations counted": 0,
            })
            continue

        mask = (~eligible[sim_col].isna()) & (~eligible[target_col].isna())
        if not mask.any():
            component_lookup[key] = {"abs_delta": None, "sqrt_abs_delta": None}
            rows.append({
                "Component": label,
                "Simulation mean (%)": np.nan,
                "Target mean (%)": np.nan,
                "Mean |Δ| (pp)": np.nan,
                "Mean |Δ√%|": np.nan,
                "Combinations counted": 0,
            })
            continue

        subset = eligible.loc[mask, [sim_col, target_col]].astype(float)
        sim_mean = float(subset[sim_col].mean(skipna=True))
        target_mean = float(subset[target_col].mean(skipna=True))
        abs_delta = float((subset[sim_col] - subset[target_col]).abs().mean(skipna=True))
        # Square-root-scale delta: sqrt applied to the 0-100 % values so that units
        # run 0–10 (√100 = 10) and differences at low prevalence are penalised more.
        sqrt_abs_delta = float(
            (np.sqrt(subset[sim_col].clip(lower=0)) - np.sqrt(subset[target_col].clip(lower=0)))
            .abs()
            .mean(skipna=True)
        )
        combo_count = int(mask.sum())

        component_lookup[key] = {"abs_delta": abs_delta, "sqrt_abs_delta": sqrt_abs_delta}
        rows.append({
            "Component": label,
            "Simulation mean (%)": sim_mean,
            "Target mean (%)": target_mean,
            "Mean |Δ| (pp)": abs_delta,
            "Mean |Δ√%|": sqrt_abs_delta,
            "Combinations counted": combo_count,
        })

    component_df = pd.DataFrame(rows, columns=columns)
    return component_lookup, component_df


def _infection_benchmark_pairs(resistance_df: pd.DataFrame) -> pd.DataFrame:
    """Use the same measured pairs for the snapshot mean and Figure 12.

    Keep this separate from scoring. The tail gate must still see eligible
    rows that lack a finite measurement or target.
    """
    eligible = _filter_resistance_rows_for_fit(resistance_df)
    columns = [RESISTANCE_SIM_COL, RESISTANCE_TARGET_COL]
    if eligible.empty or any(column not in eligible for column in columns):
        return eligible.iloc[:0]
    eligible = eligible.copy()
    eligible[columns] = eligible[columns].apply(pd.to_numeric, errors="coerce")
    values = eligible[columns].to_numpy(dtype=float, na_value=np.nan)
    return eligible.loc[np.isfinite(values).all(axis=1)]


def _calculate_overall_resistance(resistance_df: pd.DataFrame) -> Tuple[Optional[float], Optional[float], int]:
    eligible = _infection_benchmark_pairs(resistance_df)
    if eligible.empty:
        return None, None, 0

    sim_mean = eligible[RESISTANCE_SIM_COL].mean(skipna=True)
    target_mean = eligible[RESISTANCE_TARGET_COL].mean(skipna=True)

    sim_value = float(sim_mean) if not pd.isna(sim_mean) else None
    target_value = float(target_mean) if not pd.isna(target_mean) else None

    return sim_value, target_value, len(eligible)


def _calculate_resistance_fit_metrics(
    resistance_df: pd.DataFrame,
) -> Tuple[Dict[str, Optional[float]], pd.DataFrame]:
    metrics: Dict[str, Optional[float]] = {
        "infection_abs_delta": None,
        "average_resistant_abs_delta": None,
        "weighted_overall_abs_delta": None,
        "infection_sqrt_abs_delta": None,
        "average_resistant_sqrt_abs_delta": None,
        "weighted_overall_sqrt_abs_delta": None,
    }

    empty_result = (metrics, pd.DataFrame(columns=[
        "Component",
        "Simulation mean (%)",
        "Target mean (%)",
        "Mean |Δ| (pp)",
        "Mean |Δ√%|",
        "Combinations counted",
    ]))

    if resistance_df.empty:
        return empty_result

    component_lookup, component_df = _compute_resistance_component_stats(resistance_df)

    metrics["infection_abs_delta"] = component_lookup.get("infection", {}).get("abs_delta")
    metrics["average_resistant_abs_delta"] = component_lookup.get("average", {}).get("abs_delta")
    metrics["infection_sqrt_abs_delta"] = component_lookup.get("infection", {}).get("sqrt_abs_delta")
    metrics["average_resistant_sqrt_abs_delta"] = component_lookup.get("average", {}).get("sqrt_abs_delta")

    weighted_sum = 0.0
    total_weight = 0.0
    sqrt_weighted_sum = 0.0
    sqrt_total_weight = 0.0

    infection_abs = metrics["infection_abs_delta"]
    average_abs = metrics["average_resistant_abs_delta"]
    infection_sqrt = metrics["infection_sqrt_abs_delta"]
    average_sqrt = metrics["average_resistant_sqrt_abs_delta"]

    if infection_abs is not None:
        weighted_sum += 3.0 * infection_abs
        total_weight += 3.0
    if average_abs is not None:
        weighted_sum += average_abs
        total_weight += 1.0
    if infection_sqrt is not None:
        sqrt_weighted_sum += 3.0 * infection_sqrt
        sqrt_total_weight += 3.0
    if average_sqrt is not None:
        sqrt_weighted_sum += average_sqrt
        sqrt_total_weight += 1.0

    if total_weight > 0.0:
        metrics["weighted_overall_abs_delta"] = weighted_sum / total_weight
    if sqrt_total_weight > 0.0:
        metrics["weighted_overall_sqrt_abs_delta"] = sqrt_weighted_sum / sqrt_total_weight

    return metrics, component_df


def _render_table_with_alignment(
    df: pd.DataFrame,
    left_columns: Optional[Set[str]] = None,
) -> str:
    if df.empty:
        return ""

    left_columns = left_columns or set()
    columns = list(df.columns)
    string_rows = []
    widths: Dict[str, int] = {col: len(str(col)) for col in columns}

    # Iterate the same rectangular values as iterrows without constructing
    # an indexed Series for every already formatted line of the benchmark.
    rows = df.to_numpy() if df.columns.is_unique else (
        [row.get(col) for col in columns] for _, row in df.iterrows()
    )
    for row in rows:
        row_values = []
        for col, value in zip(columns, row):
            if value is None:
                value_str = "---"
            elif not isinstance(value, str) and pd.isna(value):
                value_str = "---"
            else:
                value_str = str(value)
            widths[col] = max(widths[col], len(value_str))
            row_values.append(value_str)
        string_rows.append(row_values)

    def _align(text: str, col: str) -> str:
        width = widths[col]
        return text.ljust(width) if col in left_columns else text.rjust(width)

    header = "  ".join(_align(col, col) for col in columns)
    lines = [header]
    for row_values in string_rows:
        cells = [
            _align(value, col)
            for value, col in zip(row_values, columns)
        ]
        lines.append("  ".join(cells))

    return "\n".join(lines)


def _build_mean_abs_gap_tables(
    resistance_df: pd.DataFrame,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    bacteria_columns = ["Bacteria", "Mean |Δ| (pp)", "Combinations counted"]
    drug_columns = ["Drug", "Mean |Δ| (pp)", "Bacteria counted"]

    if resistance_df is None or resistance_df.empty:
        return pd.DataFrame(columns=bacteria_columns), pd.DataFrame(columns=drug_columns)

    working = _filter_resistance_rows_for_fit(resistance_df)
    if working.empty:
        return pd.DataFrame(columns=bacteria_columns), pd.DataFrame(columns=drug_columns)
    working[RESISTANCE_SIM_COL] = pd.to_numeric(working.get(RESISTANCE_SIM_COL), errors="coerce")
    working[RESISTANCE_TARGET_COL] = pd.to_numeric(working.get(RESISTANCE_TARGET_COL), errors="coerce")
    working[RESISTANCE_DELTA_COL] = pd.to_numeric(working.get(RESISTANCE_DELTA_COL), errors="coerce")

    working["abs_delta"] = (working[RESISTANCE_SIM_COL] - working[RESISTANCE_TARGET_COL]).abs()
    working = working.dropna(subset=["abs_delta", "Bacteria", "Drug"])
    if working.empty:
        return pd.DataFrame(columns=bacteria_columns), pd.DataFrame(columns=drug_columns)

    def _format_table(group_col: str, count_label: str) -> pd.DataFrame:
        grouped = (
            working.groupby(group_col)["abs_delta"]
            .agg(["mean", "count"])
            .reset_index()
        )
        grouped.rename(columns={
            group_col: group_col,
            "mean": "Mean |Δ| (pp)",
            "count": count_label,
        }, inplace=True)
        grouped["Mean |Δ| (pp)"] = grouped["Mean |Δ| (pp)"].round(2)
        grouped[count_label] = grouped[count_label].astype("Int64")
        grouped.sort_values(by="Mean |Δ| (pp)", ascending=False, inplace=True)
        return grouped

    def _append_mean_row(table: pd.DataFrame, label: str, count_label: str) -> pd.DataFrame:
        if table.empty:
            return table

        mean_value = table["Mean |Δ| (pp)"].astype(float).mean(skipna=True)
        new_row = {}
        for col in table.columns:
            if col == table.columns[0]:
                new_row[col] = label
            elif col == "Mean |Δ| (pp)":
                new_row[col] = round(float(mean_value), 2)
            elif col == count_label:
                new_row[col] = pd.NA
            else:
                new_row[col] = pd.NA

        # Use pd.concat instead of .loc assignment to avoid FutureWarning
        new_row_df = pd.DataFrame([new_row], columns=table.columns)
        return pd.concat([table, new_row_df], ignore_index=True)

    bacteria_table = _format_table("Bacteria", "Combinations counted")
    bacteria_table = _append_mean_row(bacteria_table, "Mean across bacteria", "Combinations counted")

    drug_table = _format_table("Drug", "Bacteria counted")
    drug_table = _append_mean_row(drug_table, "Mean across drugs", "Bacteria counted")
    return (
        bacteria_table if not bacteria_table.empty else pd.DataFrame(columns=bacteria_columns),
        drug_table if not drug_table.empty else pd.DataFrame(columns=drug_columns),
    )


def _calculate_calibration_score(
    targets: CalibrationTargets,
    headline_df: pd.DataFrame,
    drug_class_history_df: pd.DataFrame,
    resistance_df: pd.DataFrame,
    microbiome_df: pd.DataFrame,
    bacteria_burden_df: pd.DataFrame,
    resistance_fit_metrics: Dict[str, Optional[float]],
    resistance_locus_df: Optional[pd.DataFrame] = None,
) -> Dict[str, object]:
    config = targets.calibration_score_config or DEFAULT_CALIBRATION_SCORE_CONFIG
    if not bool(config.get("enabled", True)):
        return {
            "enabled": False,
            "overall_score": None,
            "overall_label": "disabled",
            "passed_gates": True,
            "gate_rows": pd.DataFrame(columns=["Gate", "Metric", "Value", "Operator", "Threshold", "Passed", "Reason", "Detail"]),
            "block_rows": pd.DataFrame(columns=["Block", "Score", "Weight", "Weighted contribution", "Targets"]),
            "top_contributors": pd.DataFrame(columns=["Block", "Target", "Distance", "Detail"]),
        }

    cap = _coerce_float(config.get("cap")) or 4.0
    weights_cfg = config.get("weights") if isinstance(config.get("weights"), dict) else {}
    thresholds_cfg = config.get("thresholds") if isinstance(config.get("thresholds"), dict) else {}
    gate_cfg = config.get("gates") if isinstance(config.get("gates"), dict) else {}

    block_score_rows: List[Dict[str, object]] = []
    gate_rows: List[Dict[str, object]] = []
    contributors: List[Dict[str, object]] = []
    block_weight_values: List[Tuple[Optional[float], float]] = []

    def add_block(block_key: str, score: Optional[float], target_count: int) -> None:
        weight = _coerce_float(weights_cfg.get(block_key)) or 0.0
        weighted_contribution = score * weight if score is not None else None
        block_score_rows.append({
            "Block": CALIBRATION_SCORE_BLOCK_LABELS.get(block_key, block_key.replace("_", " ").title()),
            "Score": score,
            "Weight": weight,
            "Weighted contribution": weighted_contribution,
            "Targets": target_count,
        })
        block_weight_values.append((score, weight))

    headline_config = config.get("headline") if isinstance(config.get("headline"), dict) else {}
    headline_metric_overrides = (
        headline_config.get("metric_overrides")
        if isinstance(headline_config.get("metric_overrides"), dict)
        else {}
    )
    headline_values: List[Tuple[Optional[float], float]] = []
    headline_target_count = 0
    headline_row_lookup: Dict[str, pd.Series] = {}
    if not headline_df.empty and "Metric" in headline_df.columns:
        for _, row in headline_df.iterrows():
            headline_row_lookup[str(row.get("Metric"))] = row

    for metric in targets.headline_metrics:
        if not isinstance(metric, dict):
            continue
        key = str(metric.get("key") or "").strip()
        label = str(metric.get("label") or key).strip()
        if not key or label not in headline_row_lookup:
            continue
        row = headline_row_lookup[label]
        simulation = _coerce_float(row.get("Simulation"))
        target = _coerce_float(row.get("Target"))
        if simulation is None or target is None:
            continue

        override = headline_metric_overrides.get(key) if isinstance(headline_metric_overrides.get(key), dict) else {}
        relative_tolerance = _coerce_float(override.get("relative_tolerance"))
        minimum_scale = _coerce_float(override.get("minimum_absolute_scale"))
        absolute_tolerance = _coerce_float(override.get("absolute_tolerance"))
        metric_weight = _coerce_float(override.get("weight")) or 1.0

        if absolute_tolerance is not None:
            distance = _capped_distance(simulation - target, absolute_tolerance, cap)
            detail = f"|Δ|={abs(simulation - target):.2f}, scale={absolute_tolerance:.2f}"
        else:
            scale = _relative_scale(
                target,
                relative_tolerance if relative_tolerance is not None else (_coerce_float(headline_config.get("relative_tolerance")) or 0.15),
                minimum_scale if minimum_scale is not None else (_coerce_float(headline_config.get("minimum_absolute_scale")) or 0.1),
            )
            distance = _capped_distance(simulation - target, scale, cap)
            detail = f"|Δ|={abs(simulation - target):.2f}, scale={scale:.2f}" if scale is not None else ""

        if distance is None:
            continue

        headline_values.append((distance, metric_weight))
        headline_target_count += 1
        contributors.append({
            "Block": CALIBRATION_SCORE_BLOCK_LABELS["headline"],
            "Target": label,
            "Distance": distance,
            "Detail": detail,
        })

        metric_gate = gate_cfg.get(key) if isinstance(gate_cfg.get(key), dict) else None
        if metric_gate is not None and target != 0:
            gate_tolerance = _coerce_float(metric_gate.get("relative_tolerance"))
            if gate_tolerance is not None:
                relative_error = abs(simulation - target) / abs(target)
                passed = relative_error <= gate_tolerance
                gate_rows.append({
                    "Gate": label,
                    "Metric": "absolute relative error",
                    "Value": relative_error,
                    "Operator": "<=",
                    "Threshold": gate_tolerance,
                    "Passed": "yes" if passed else "no",
                    "Reason": "within threshold" if passed else "exceeds threshold",
                    "Detail": f"relative error={relative_error * 100.0:.1f}% (limit {gate_tolerance * 100.0:.1f}%)",
                })

    add_block("headline", _weighted_mean(headline_values), headline_target_count)

    drug_usage_config = config.get("drug_usage") if isinstance(config.get("drug_usage"), dict) else {}
    drug_usage_values: List[Tuple[Optional[float], float]] = []
    drug_usage_target_count = 0
    share_col = f"Share {targets.target_year} (%)"
    target_col = f"Target {targets.target_year} (%)"
    drug_tolerance = _coerce_float(drug_usage_config.get("absolute_tolerance_pp")) or 3.0
    if not drug_class_history_df.empty and share_col in drug_class_history_df.columns and target_col in drug_class_history_df.columns:
        for _, row in drug_class_history_df.iterrows():
            simulation = _coerce_float(row.get(share_col))
            target = _coerce_float(row.get(target_col))
            label = str(row.get("Class") or "").strip()
            if simulation is None or target is None or not label:
                continue
            # Frozen J04AB share predates explicit TB consumption. Its
            # old value stays visible for audit but cannot define a fit.
            if label == "Rifamycins (J04AB)":
                continue
            distance = _capped_distance(simulation - target, drug_tolerance, cap)
            if distance is None:
                continue
            drug_usage_values.append((distance, 1.0))
            drug_usage_target_count += 1
            contributors.append({
                "Block": CALIBRATION_SCORE_BLOCK_LABELS["drug_usage"],
                "Target": label,
                "Distance": distance,
                "Detail": f"|Δ|={abs(simulation - target):.2f} pp, scale={drug_tolerance:.2f} pp",
            })

    add_block("drug_usage", _weighted_mean(drug_usage_values), drug_usage_target_count)

    resistance_config = config.get("resistance") if isinstance(config.get("resistance"), dict) else {}
    resistance_weights = (
        resistance_config.get("component_weights")
        if isinstance(resistance_config.get("component_weights"), dict)
        else {}
    )
    resistance_tolerances = (
        resistance_config.get("tolerances_pp")
        if isinstance(resistance_config.get("tolerances_pp"), dict)
        else {}
    )
    resistance_values: List[Tuple[Optional[float], float]] = []
    resistance_target_count = 0
    infection_normalized_distances: List[float] = []
    infection_tail_invalid_reason: Optional[str] = None
    component_columns = [
        ("infection", "Infection resistance", RESISTANCE_SIM_COL, RESISTANCE_TARGET_COL),
        ("average", "Average resistant", "Average resistant simulation", "Average resistant target"),
    ]
    for component_key, component_label, sim_col, target_col_name in component_columns:
        eligible = _filter_resistance_rows_for_fit(resistance_df, component_key)
        if eligible.empty or sim_col not in eligible.columns or target_col_name not in eligible.columns:
            continue
        if component_key in resistance_tolerances:
            configured_tolerance = _coerce_float(resistance_tolerances[component_key])
            if configured_tolerance is None:
                raise ValueError(
                    f"{component_key} resistance tolerance must be numeric and finite"
                )
            tolerance = configured_tolerance
        else:
            tolerance = 10.0
        if component_key == "infection" and (
            not np.isfinite(tolerance) or tolerance <= 0
        ):
            raise ValueError("infection resistance tolerance must be positive and finite")
        component_weight = _coerce_float(resistance_weights.get(component_key)) or 1.0
        subset = eligible[["Bacteria", "Drug", sim_col, target_col_name]].copy()
        subset[sim_col] = pd.to_numeric(subset[sim_col], errors="coerce")
        subset[target_col_name] = pd.to_numeric(subset[target_col_name], errors="coerce")
        if component_key == "infection":
            missing_sim = ~np.isfinite(subset[sim_col])
            missing_target = ~np.isfinite(subset[target_col_name])
            invalid = missing_sim | missing_target
            if invalid.any():
                first = subset.loc[invalid].iloc[0]
                infection_tail_invalid_reason = (
                    f"Eligible pairs that lack finite numeric values: {int(invalid.sum())} "
                    f"(simulation {int(missing_sim.sum())}, reference {int(missing_target.sum())}). "
                    f"First affected pair is {first['Bacteria']} / {first['Drug']}."
                )
        subset = subset.dropna(subset=[sim_col, target_col_name])
        for bacterium, drug, observed, reference in subset.itertuples(index=False, name=None):
            simulation = _coerce_float(observed)
            target = _coerce_float(reference)
            if simulation is None or target is None:
                continue
            normalized_distance = abs(simulation - target) / tolerance
            distance = min(normalized_distance, cap)
            if distance is None:
                continue
            resistance_values.append((distance, component_weight))
            resistance_target_count += 1
            if component_key == "infection":
                infection_normalized_distances.append(normalized_distance)
            contributors.append({
                "Block": CALIBRATION_SCORE_BLOCK_LABELS["resistance"],
                "Target": f"{bacterium} / {drug} ({component_label})",
                "Distance": distance,
                "Detail": f"|Δ|={abs(simulation - target):.2f} pp, scale={tolerance:.2f} pp",
            })

    weighted_resistance_abs_delta = _coerce_float(resistance_fit_metrics.get("weighted_overall_abs_delta"))
    resistance_gate = gate_cfg.get("resistance_weighted_abs_delta_pp") if isinstance(gate_cfg.get("resistance_weighted_abs_delta_pp"), dict) else None
    if resistance_gate is not None:
        maximum = _coerce_float(resistance_gate.get("max"))
        if weighted_resistance_abs_delta is not None and maximum is not None:
            gate_rows.append({
                "Gate": "Weighted resistance mean |Δ|",
                "Metric": "weighted mean absolute difference (pp)",
                "Value": weighted_resistance_abs_delta,
                "Operator": "<=",
                "Threshold": maximum,
                "Passed": "yes" if weighted_resistance_abs_delta <= maximum else "no",
                "Reason": "within threshold" if weighted_resistance_abs_delta <= maximum else "exceeds threshold",
                "Detail": f"{weighted_resistance_abs_delta:.2f} pp (limit {maximum:.2f} pp)",
            })
        else:
            gate_rows.append({
                "Gate": "Weighted resistance mean |Δ|", "Metric": "weighted mean absolute difference (pp)",
                "Value": weighted_resistance_abs_delta, "Operator": "<=", "Threshold": maximum,
                "Passed": "no", "Reason": "unavailable: missing finite metric or threshold",
                "Detail": "gate unavailable; treated as not passed",
            })

    tail_gate = gate_cfg.get("infection_resistance_distance_percentile") if isinstance(gate_cfg.get("infection_resistance_distance_percentile"), dict) else None
    if tail_gate is not None:
        raw_maximum = tail_gate.get("max")
        raw_percentile = tail_gate.get("percentile")
        maximum = _coerce_float(raw_maximum)
        percentile = _coerce_float(raw_percentile)
        if raw_percentile is not None and percentile is None:
            raise ValueError("infection_resistance_distance_percentile.percentile must be finite")
        if raw_maximum is not None and maximum is None:
            raise ValueError("infection_resistance_distance_percentile.max must be finite")
        if percentile is not None and (
            not np.isfinite(percentile) or not 0.0 <= percentile <= 100.0
        ):
            raise ValueError("infection_resistance_distance_percentile.percentile must be between 0 and 100")
        if maximum is None or not np.isfinite(maximum) or maximum < 0:
            raise ValueError("infection_resistance_distance_percentile.max must be finite and non-negative")
        gate_name = f"Infection-resistance normalized distance p{percentile:g}" if percentile is not None else "Infection-resistance normalized distance percentile"
        if infection_normalized_distances and percentile is not None and infection_tail_invalid_reason is None:
            tail_distance = float(np.percentile(infection_normalized_distances, percentile))
            worst_distance = max(infection_normalized_distances)
            gate_rows.append({
                "Gate": gate_name, "Metric": f"p{percentile:g} uncapped normalized distance",
                "Value": tail_distance, "Operator": "<=", "Threshold": maximum,
                "Passed": "yes" if tail_distance <= maximum else "no",
                "Reason": "within threshold" if tail_distance <= maximum else "exceeds threshold",
                "Detail": f"n={len(infection_normalized_distances)}; NumPy linear p{percentile:g}={tail_distance:.2f} (inclusive limit {maximum:.2f}); worst={worst_distance:.2f}",
            })
        else:
            gate_rows.append({
                "Gate": gate_name, "Metric": "uncapped normalized distance percentile",
                "Value": np.nan, "Operator": "<=", "Threshold": maximum,
                "Passed": "no", "Reason": f"unavailable: {infection_tail_invalid_reason or 'no finite eligible distribution'}",
                "Detail": (
                    f"Check unavailable across {len(infection_normalized_distances)} finite comparisons. "
                    f"{infection_tail_invalid_reason or 'No finite eligible distribution.'}"
                ),
            })

    add_block("resistance", _weighted_mean(resistance_values), resistance_target_count)

    burden_config = config.get("burden") if isinstance(config.get("burden"), dict) else {}
    burden_values: List[Tuple[Optional[float], float]] = []
    burden_target_count = 0
    burden_relative_tolerance = _coerce_float(burden_config.get("relative_tolerance")) or 0.50
    burden_min_scales = (
        burden_config.get("minimum_absolute_scales")
        if isinstance(burden_config.get("minimum_absolute_scales"), dict)
        else {}
    )
    burden_metrics = [
        ("By-bacteria infection incidence", "Infection target (%)", "Infection simulation (%)", burden_min_scales.get("infection", 0.05)),
        ("By-bacteria carriage", "Carriage target (%)", "Carriage simulation (%)", burden_min_scales.get("carriage", 0.05)),
        ("By-bacteria deaths", "Deaths target (millions)", "Deaths simulation (millions)", burden_min_scales.get("deaths", 0.01)),
    ]
    for label, target_column_name, simulation_column_name, minimum_scale in burden_metrics:
        if bacteria_burden_df.empty:
            continue
        target_series = pd.to_numeric(bacteria_burden_df.get(target_column_name), errors="coerce")
        simulation_series = pd.to_numeric(bacteria_burden_df.get(simulation_column_name), errors="coerce")
        valid_mask = target_series.notna() & simulation_series.notna()
        if target_column_name == "Deaths target (millions)" and "Bacteria" in bacteria_burden_df:
            valid_mask &= ~bacteria_burden_df["Bacteria"].map(_is_infection_death_excluded_bacteria)
        if not valid_mask.any():
            continue
        target_values = target_series[valid_mask]
        simulation_values = simulation_series[valid_mask]
        scales = np.maximum(np.abs(target_values) * burden_relative_tolerance, float(minimum_scale))
        distances = np.minimum(np.abs(simulation_values - target_values) / scales, cap)
        if len(distances) == 0:
            continue
        block_distance = float(np.mean(distances))
        burden_values.append((block_distance, 1.0))
        burden_target_count += int(len(distances))
        contributors.append({
            "Block": CALIBRATION_SCORE_BLOCK_LABELS["burden"],
            "Target": label,
            "Distance": block_distance,
            "Detail": f"mean normalized distance across {len(distances)} bacteria",
        })

    add_block("burden", _weighted_mean(burden_values), burden_target_count)

    # ── Resistance locus block: |log(sim_ratio / target_ratio)| per bacterium ──
    locus_values: List[Tuple[Optional[float], float]] = []
    locus_target_count = 0
    locus_cap = cap  # same cap as other blocks (default 4.0)
    if resistance_locus_df is not None and not resistance_locus_df.empty:
        for _, row in resistance_locus_df.iterrows():
            sim_ratio = row.get("Sim H:C ratio")
            target_ratio = row.get("Target H:C ratio")
            n_infections = row.get("Total New Infections", 0.0)
            bacteria_name = row.get("Bacteria", "")
            if (
                sim_ratio is None or target_ratio is None
                or not np.isfinite(sim_ratio) or not np.isfinite(target_ratio)
                or sim_ratio <= 0 or target_ratio <= 0
                or n_infections <= 0
            ):
                continue
            log_distance = min(abs(np.log(sim_ratio / target_ratio)), locus_cap)
            # Weight by infection volume so rare bugs with noisy ratios don't dominate
            locus_values.append((log_distance, float(n_infections)))
            locus_target_count += 1
            contributors.append({
                "Block": CALIBRATION_SCORE_BLOCK_LABELS["resistance_locus"],
                "Target": f"{bacteria_name} (H:C ratio)",
                "Distance": log_distance,
                "Detail": f"sim={sim_ratio:.2f} target={target_ratio:.2f} |ln|={log_distance:.3f}",
            })
    add_block("resistance_locus", _weighted_mean(locus_values), locus_target_count)

    overall_score = _weighted_mean(block_weight_values)
    overall_label = _score_label(overall_score, thresholds_cfg)

    gate_df = pd.DataFrame(gate_rows)
    passed_gates = True
    if not gate_df.empty:
        passed_gates = bool((gate_df["Passed"] == "yes").all())

    block_df = pd.DataFrame(
        block_score_rows,
        columns=["Block", "Score", "Weight", "Weighted contribution", "Targets"],
    )

    contributors_df = pd.DataFrame(
        contributors,
        columns=["Block", "Target", "Distance", "Detail"],
    )
    contributors_note = ""
    if not contributors_df.empty:
        contributors_df = contributors_df.sort_values(by=["Distance", "Block", "Target"], ascending=[False, True, True])
        top_n = int(config.get("report_top_contributors", 8))
        selected_rows: List[Dict[str, object]] = []
        seen_groups: Set[str] = set()
        for row in contributors_df.to_dict("records"):
            group_key = _contributor_group_key(row.get("Block"), row.get("Target"))
            if group_key in seen_groups:
                continue
            seen_groups.add(group_key)
            selected_rows.append(row)
            if len(selected_rows) >= max(1, top_n):
                break
        contributors_df = pd.DataFrame(selected_rows, columns=["Block", "Target", "Distance", "Detail"])
        contributors_note = (
            "Resistance rows are limited to one per bacterium so a single organism does not "
            "dominate the list."
        )

    return {
        "enabled": True,
        "overall_score": overall_score,
        "overall_label": overall_label,
        "passed_gates": passed_gates,
        "gate_rows": gate_df,
        "block_rows": block_df,
        "top_contributors": contributors_df,
        "top_contributors_note": contributors_note,
    }


def _write_calibration_score_summary(
    handle,
    score_result: Dict[str, object],
) -> None:
    handle.write("Calibration Score\n")
    if not bool(score_result.get("enabled", True)):
        handle.write("(calibration score disabled)\n\n")
        return

    overall_score = _coerce_float(score_result.get("overall_score"))
    block_df = score_result.get("block_rows")
    gate_df = score_result.get("gate_rows")
    contributors_df = score_result.get("top_contributors")
    contributors_note = str(score_result.get("top_contributors_note") or "")

    handle.write(f"- Overall score: {overall_score:,.3f}\n" if overall_score is not None else "- Overall score: n/a\n")
    # Keep the historical field name for readers of saved snapshots. A missing
    # reference cannot establish either agreement or a threshold violation.
    unavailable_count = 0
    if not isinstance(gate_df, pd.DataFrame) or gate_df.empty:
        status = "not evaluated"
    else:
        unavailable = gate_df[["Value", "Threshold"]].isna().any(axis=1)
        unavailable_count = int(unavailable.sum())
        exceeded = (gate_df["Passed"] == "no") & ~unavailable
        if exceeded.any():
            status = "failed"
        elif unavailable_count:
            status = "incomplete"
        else:
            status = "passed" if score_result.get("passed_gates") else "failed"
    handle.write(f"- Acceptance gates: {status}\n")
    if unavailable_count:
        handle.write(f"- Checks unavailable: {unavailable_count} of {len(gate_df)}\n")

    if isinstance(block_df, pd.DataFrame) and not block_df.empty:
        display_df = block_df.copy()
        display_df["Targets"] = display_df["Targets"].astype("Int64")
        handle.write("\nBlock Scores\n")
        handle.write(
            display_df.to_string(
                index=False,
                float_format=lambda x: f"{x:,.3f}",
                na_rep="---",
            )
        )
        handle.write("\n")

    if isinstance(gate_df, pd.DataFrame) and not gate_df.empty:
        handle.write("\nAcceptance Gates\n")
        gate_display = gate_df[["Gate", "Passed", "Detail"]].copy()
        handle.write(
            _render_table_with_alignment(
                gate_display,
                left_columns={"Gate", "Passed", "Detail"},
            )
        )
        handle.write("\n")

    if isinstance(contributors_df, pd.DataFrame) and not contributors_df.empty:
        handle.write("\nLargest Contributors\n")
        if contributors_note:
            handle.write(f"{contributors_note}\n")
        handle.write(
            contributors_df.to_string(
                index=False,
                float_format=lambda x: f"{x:,.3f}",
                na_rep="---",
            )
        )
        handle.write("\n")

    handle.write("\n")



def _calculate_syndrome_incidence_table(
    year_df: pd.DataFrame,
    window_years: float
) -> pd.DataFrame:
    columns = [
        "Syndrome", 
        "Incidence per 100k per year", 
        "Share of total (%)"
    ]
    if year_df.empty:
        return pd.DataFrame(columns=columns)

    missing_syndrome_columns = [
        column
        for column in SYNDROME_ACQUISITION_COLUMNS
        if column not in year_df.columns
    ]
    if missing_syndrome_columns:
        raise ValueError(
            "Syndrome incidence requires all ten infection-acquisition columns; "
            "missing " + ", ".join(missing_syndrome_columns)
        )
        
    population_series = year_df.get("total_population")
    if population_series is None or population_series.empty:
        return pd.DataFrame(columns=columns)
        
    avg_population = float(population_series.mean(skipna=True))
    if not np.isfinite(avg_population) or avg_population <= 0:
        return pd.DataFrame(columns=columns)
        
    annualization_factor = window_years if np.isfinite(window_years) and window_years > 0 else 1.0
    
    syndrome_labels = {
        1: "Urinary tract",
        2: "Skin and soft tissue",
        3: "Respiratory",
        4: "Bloodstream",
        5: "Intra-abdominal",
        6: "Central nervous system",
        7: "Gastrointestinal",
        8: "Genital",
        9: "Bone and joint",
        10: "Other"
    }
    
    records = []
    total_all_syndromes = 0.0
    syndrome_totals = {}
    
    for sid, label in syndrome_labels.items():
        col = SYNDROME_ACQUISITION_COLUMNS[sid - 1]
        yearly_infections = float(year_df[col].sum(skipna=True)) / annualization_factor
        syndrome_totals[sid] = yearly_infections
        total_all_syndromes += yearly_infections
            
    for sid, label in syndrome_labels.items():
        val = syndrome_totals[sid]
        incidence_per_100k = (val * 100_000.0) / avg_population if avg_population > 0 else 0.0
        share_pct = (val / total_all_syndromes * 100.0) if total_all_syndromes > 0 else 0.0
        
        records.append({
            "Syndrome": label,
            "Incidence per 100k per year": incidence_per_100k,
            "Share of total (%)": share_pct
        })
        
    records.append({
        "Syndrome": "TOTAL",
        "Incidence per 100k per year": (total_all_syndromes * 100_000.0) / avg_population if avg_population > 0 else 0.0,
        "Share of total (%)": 100.0 if total_all_syndromes > 0 else 0.0
    })
        
    return pd.DataFrame(records, columns=columns)


def _write_scoped_death_header(handle, tables: ScopedDeathTables) -> None:
    if tables.unavailable is not None:
        handle.write(f"Scoped infection-death output: unavailable ({tables.unavailable}).\n\n")
        return
    handle.write(f"Scoped infection-death schema: {tables.schema_version}\n")
    handle.write(f"Scoped infection-death source commit: {tables.source_commit}\n")
    handle.write(f"Scoped infection-death executable SHA-256: {tables.binary_sha256}\n")
    if tables.full_sha256:
        handle.write(f"Scoped infection-death Full CSV SHA-256: {tables.full_sha256}\n")
    if tables.sidecar_sha256:
        handle.write(f"Scoped infection-death sidecar SHA-256: {tables.sidecar_sha256}\n")
    handle.write(f"Scoped infection-death artifact identity: {tables.artifact_id}\n")
    handle.write(f"Scoped infection-death numeric run ID: {tables.numeric_run_id}\n")
    handle.write(f"Scoped infection-death observation window: {tables.observation_window}.\n\n")


def _write_scoped_death_reporting(handle, tables: ScopedDeathTables) -> None:
    """Write two exact count partitions and their shared age-region rates."""

    for dimension, table in (
        ("Age Group", tables.age_table),
        ("Region", tables.region_table),
    ):
        handle.write(f"Infection Death Counts by {dimension}\n")
        if tables.observation_window:
            handle.write(f"Observation window: {tables.observation_window}.\n")
        if tables.unavailable:
            handle.write(f"Unavailable: {tables.unavailable}.\n\n")
            continue
        display = table.copy()
        for column in COUNT_COLUMNS:
            display[column] = display[column].map(
                lambda value: "---" if pd.isna(value) else f"{value:,.0f}"
            )
        handle.write(_render_table_with_alignment(display, left_columns={dimension}))
        handle.write("\n\n")

    handle.write(
        "Infection Death Rates by Age Group and Region"
        " (deaths per 100,000 person-years; sepsis + infection_non_sepsis combined)\n"
    )
    if tables.observation_window:
        handle.write(f"Observation window: {tables.observation_window}.\n")
    if tables.unavailable:
        handle.write(f"Unavailable: {tables.unavailable}.\n\n")
    else:
        handle.write(
            tables.age_region_rates.to_string(
                index=False,
                float_format=lambda value: f"{value:,.1f}",
                na_rep="---",
            )
        )
        handle.write("\n\n")


def _calculate_age_region_death_rate_table(
    year_df: pd.DataFrame,
    window_years: float,
) -> pd.DataFrame:
    """Legacy rate helper. Production uses reconciled observations in ScopedDeathTables."""

    region_names = ['north_america', 'south_america', 'africa', 'asia', 'europe', 'oceania']
    region_labels = ['N. America', 'S. America', 'Africa', 'Asia', 'Europe', 'Oceania']
    age_groups = ['0_5', '6_14', '15_49', '50_79', '80plus']
    age_labels = ['0-5yr', '6-14yr', '15-49yr', '50-79yr', '80+yr']

    if year_df.empty or not (np.isfinite(window_years) and window_years > 0):
        return pd.DataFrame()

    records = []
    for age_group, age_label in zip(age_groups, age_labels):
        row: Dict[str, object] = {'Age Group': age_label}
        for region, region_label in zip(region_names, region_labels):
            prop_col = f"{region}_prop_age_{age_group}"
            sepsis_col = f"{region}_prop_age_{age_group}_deaths_sepsis"
            non_sepsis_col = f"{region}_prop_age_{age_group}_deaths_infection_non_sepsis"
            pop_col = f"{region}_population"

            missing = [c for c in (prop_col, sepsis_col, non_sepsis_col, pop_col) if c not in year_df.columns]
            if missing:
                row[region_label] = np.nan
                continue

            total_deaths = float(
                year_df[sepsis_col].sum(skipna=True) + year_df[non_sepsis_col].sum(skipna=True)
            )
            population = pd.to_numeric(year_df[pop_col], errors="coerce")
            age_share = pd.to_numeric(year_df[prop_col], errors="coerce")
            if (
                population.isna().any()
                or age_share.isna().any()
                or not np.isfinite(population).all()
                or not np.isfinite(age_share).all()
                or not population.ge(0).all()
                or not age_share.between(0, 1).all()
            ):
                row[region_label] = np.nan
                continue

            person_years = float((population * age_share).sum()) / 365.0
            if person_years > 0 and np.isfinite(person_years):
                row[region_label] = total_deaths / person_years * 100_000.0
            else:
                row[region_label] = np.nan

        records.append(row)

    if not records:
        return pd.DataFrame()

    cols = ['Age Group'] + region_labels
    return pd.DataFrame(records, columns=cols)


def generate_calibration_summary(
    config: Optional[PlotConfig] = None, *, expected_run_id: int | None = None,
) -> Optional[Path]:
    """Generate calibration summary file and return its path."""

    context = _gather_calibration_context(config, expected_run_id=expected_run_id)
    if context is None:
        print("[WARNING] No simulation data available for calibration summary.")
        return None

    context_config = context.get("config")
    if not isinstance(context_config, PlotConfig):
        raise TypeError("Calibration context missing PlotConfig instance")
    config = context_config

    targets_obj = context.get("targets")
    if not isinstance(targets_obj, CalibrationTargets):
        raise TypeError("Calibration context missing CalibrationTargets instance")
    targets = targets_obj

    df_obj = context.get("df")
    if not isinstance(df_obj, pd.DataFrame):
        raise TypeError("Calibration context missing simulation dataframe")
    df = df_obj

    year_df_obj = context.get("year_df")
    if not isinstance(year_df_obj, pd.DataFrame):
        raise TypeError("Calibration context missing year slice dataframe")
    year_df = year_df_obj

    headline_df = context.get("headline_df")
    testing_summary_df = context.get("testing_summary_df")
    microbiome_df = context.get("microbiome_df")
    drug_class_history_df = context.get("drug_class_history_df")
    resistance_df = context.get("resistance_df")
    bacteria_burden_df = context.get("bacteria_burden_df")
    calibration_window_new_infections_df = context.get("calibration_window_new_infections_df")
    scoped_death_tables_obj = context.get("scoped_death_tables")

    if not isinstance(headline_df, pd.DataFrame):
        headline_df = pd.DataFrame()
    if not isinstance(testing_summary_df, pd.DataFrame):
        testing_summary_df = pd.DataFrame()
    if not isinstance(microbiome_df, pd.DataFrame):
        microbiome_df = pd.DataFrame()
    if not isinstance(drug_class_history_df, pd.DataFrame):
        drug_class_history_df = pd.DataFrame()
    if not isinstance(resistance_df, pd.DataFrame):
        resistance_df = pd.DataFrame()
    if not isinstance(bacteria_burden_df, pd.DataFrame):
        bacteria_burden_df = pd.DataFrame()
    if not isinstance(calibration_window_new_infections_df, pd.DataFrame):
        calibration_window_new_infections_df = pd.DataFrame()
    if isinstance(scoped_death_tables_obj, ScopedDeathTables):
        scoped_death_tables = scoped_death_tables_obj
    else:
        scoped_death_tables = ScopedDeathTables(
            pd.DataFrame(columns=["Age Group", *COUNT_COLUMNS]),
            pd.DataFrame(columns=["Region", *COUNT_COLUMNS]),
            pd.DataFrame(),
            "verified scoped-death observations were not admitted",
        )

    scale_factor_obj = context.get("scale_factor")
    scale_factor = float(scale_factor_obj) if isinstance(scale_factor_obj, (int, float)) else 1.0

    window_years_obj = context.get("window_years")
    window_years = float(window_years_obj) if isinstance(window_years_obj, (int, float)) else 1.0

    syndrome_df = _calculate_syndrome_incidence_table(year_df, window_years)
    regional_incidence_df, regional_incidence_unavailable = (
        calculate_regional_infection_incidence(year_df)
    )
    bacterium_region_deaths_obj = context.get("bacterium_region_deaths_df")
    bacterium_region_deaths_unavailable = context.get(
        "bacterium_region_deaths_unavailable"
    )
    if isinstance(bacterium_region_deaths_obj, pd.DataFrame):
        bacterium_region_deaths_df = bacterium_region_deaths_obj
    else:
        (
            bacterium_region_deaths_df,
            bacterium_region_deaths_unavailable,
        ) = calculate_bacterium_region_death_counts(
            year_df,
            window_years=window_years,
            scale_factor=scale_factor,
        )
    bacterium_region_deaths_display = _display_bacterium_region_death_counts(
        bacterium_region_deaths_df
    )

    window_label_obj = context.get("resistance_window_label")
    resistance_window_label = str(window_label_obj) if window_label_obj not in (None, "") else ""

    expanded_label_obj = context.get("resistance_expanded_label")
    resistance_expanded_label = str(expanded_label_obj) if expanded_label_obj not in (None, "") else ""

    overall_resistance = context.get("overall_resistance", (None, None, 0))
    resistance_fit_metrics, resistance_component_df = _calculate_resistance_fit_metrics(resistance_df)
    bacteria_gap_df, drug_gap_df = _build_mean_abs_gap_tables(resistance_df)
    resistance_locus_df = context.get("resistance_incidence_locus_df")
    calibration_window_title = str(
        context.get("calibration_window_label") or f"{targets.target_year} calibration window"
    ).replace("calibration window", "Calibration Window")
    calibration_score = _calculate_calibration_score(
        targets,
        headline_df,
        drug_class_history_df,
        resistance_df,
        microbiome_df,
        bacteria_burden_df,
        resistance_fit_metrics,
        resistance_locus_df=resistance_locus_df if isinstance(resistance_locus_df, pd.DataFrame) else None,
    )

    simulation_csv_path = context.get("simulation_csv_path")
    if simulation_csv_path is not None:
        run_identifier = extract_simulation_run_id(simulation_csv_path)
    else:
        run_identifier = extract_simulation_run_id(
            getattr(config, "simulation_run_id", None)
        )
    summary_suffix = f"_{run_identifier}" if run_identifier else ""

    output_dir = config.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / f"calibration_summary{summary_suffix}.txt"
    regional_incidence_csv_path = (
        output_dir / f"infection_incidence_by_region{summary_suffix}.csv"
    )
    bacterium_region_deaths_csv_path = (
        output_dir
        / f"all_cause_death_associations_by_bacterium_home_region{summary_suffix}.csv"
    )
    scoped_death_counts_csv_path = (
        output_dir / f"scoped_infection_death_counts{summary_suffix}.csv"
    )
    requested_window = str(
        context.get("calibration_window_year_range") or targets.target_year
    )
    observed_years = pd.to_numeric(year_df["calendar_year"], errors="raise")
    observed_first = float(observed_years.min())
    observed_last = float(observed_years.max())
    observed_first_year = int(np.floor(observed_first))
    observed_last_year = int(np.floor(observed_last))
    observed_window = (
        str(observed_first_year)
        if observed_first_year == observed_last_year
        else f"{observed_first_year}-{observed_last_year}"
    )
    if regional_incidence_unavailable is None and not regional_incidence_df.empty:
        interpretation = " ".join(
            REGIONAL_INFECTION_INCIDENCE_DESCRIPTION.splitlines()
        )
        regional_incidence_df.assign(
            **{
                "Requested window": requested_window,
                "Observed window": observed_window,
                "Observed days": len(year_df),
                "First observed calendar year": observed_first,
                "Last observed calendar year": observed_last,
                "Policy option": 0,
                "Source CSV": str(simulation_csv_path),
                "Source artifact identity": run_identifier or "unavailable",
                "Interpretation": interpretation,
            }
        ).to_csv(regional_incidence_csv_path, index=False)
    else:
        # Regeneration for the same source identity must not retain a stale
        # numeric table when the required fields are unavailable or invalid.
        regional_incidence_csv_path.unlink(missing_ok=True)
    if (
        bacterium_region_deaths_unavailable is None
        and not bacterium_region_deaths_display.empty
    ):
        bacterium_region_deaths_display.assign(
            **{
                "Requested window": requested_window,
                "Observed window": observed_window,
                "Observed days": len(year_df),
                "First observed calendar year": observed_first,
                "Last observed calendar year": observed_last,
                "Window duration (simulated years)": window_years,
                "Population scale factor": scale_factor,
                "Policy option": 0,
                "Source CSV": str(simulation_csv_path),
                "Source artifact identity": run_identifier or "unavailable",
                "Units": "mean annual all-cause associated deaths at headline population scale",
                "Interpretation": DEATH_ASSOCIATION_DESCRIPTION,
            }
        ).to_csv(bacterium_region_deaths_csv_path, index=False)
    else:
        bacterium_region_deaths_csv_path.unlink(missing_ok=True)
    if scoped_death_tables.unavailable is None:
        scoped_rows = []
        for dimension, key, table in (
            ("age", "Age Group", scoped_death_tables.age_table),
            ("region", "Region", scoped_death_tables.region_table),
        ):
            for row in table.to_dict("records"):
                scoped_rows.append({
                    "schema_version": scoped_death_tables.schema_version,
                    "source_commit": scoped_death_tables.source_commit,
                    "binary_sha256": scoped_death_tables.binary_sha256,
                    "full_sha256": scoped_death_tables.full_sha256,
                    "sidecar_sha256": scoped_death_tables.sidecar_sha256,
                    "artifact_id": scoped_death_tables.artifact_id,
                    "numeric_run_id": scoped_death_tables.numeric_run_id,
                    "observation_window": scoped_death_tables.observation_window,
                    "policy_option": 0,
                    "dimension": dimension,
                    "group": row[key],
                    COUNT_COLUMNS[0]: row[COUNT_COLUMNS[0]],
                    COUNT_COLUMNS[1]: row[COUNT_COLUMNS[1]],
                })
        pd.DataFrame(scoped_rows).to_csv(scoped_death_counts_csv_path, index=False)
    else:
        scoped_death_counts_csv_path.unlink(missing_ok=True)

    with output_path.open("w", encoding="utf-8") as handle:
        handle.write("Calibration Snapshot\n")
        handle.write("This report compares fixed simulation outputs with reference values. "
                     "It does not fit model parameters.\n")
        if targets.references is not None:
            handle.write("The AMR model has not been scientifically calibrated.\n")
        handle.write(f"Simulation source CSV: {simulation_csv_path}\n")
        if targets.references is not None:
            handle.write(f"Summary reference set: {targets.references.definition}\n")
            handle.write(f"Reference manifest SHA-256: {MANIFEST_SHA256}\n")
        handle.write(f"Target year: {targets.target_year}\n")
        handle.write(
            f"Calibration window duration: {window_years:.2f} simulated years"
            " (totals annualized to yearly equivalents)\n\n"
        )
        _write_scoped_death_header(handle, scoped_death_tables)

        population_series = year_df.get("total_population")
        if population_series is not None and not population_series.empty:
            mean_population = float(population_series.mean(skipna=True))
            final_population = float(population_series.iloc[-1])
            handle.write(
                f"Mean simulated population during target window: {mean_population:,.0f}\n"
            )
            handle.write(
                f"Final simulated population at end of window: {final_population:,.0f}\n"
            )
            if not np.isnan(scale_factor):
                handle.write(
                    f"Population scale factor relative to calibration targets: {scale_factor:,.4f}\n"
                )
            handle.write("\n")

        vector_total = _coerce_float(context.get("calibration_window_new_infections_total"))
        scalar_total = _coerce_float(context.get("scalar_new_infections_total"))
        handle.write("Calibration-Window New Infection Totals\n")
        handle.write(
            "Counts are summed over the calibration window without annualization. "
            "One person can acquire multiple organisms on the same day.\n"
        )
        if vector_total is not None:
            handle.write(f"Per-bacterium acquisition events: {_format_count(vector_total)}\n")
        if scalar_total is not None:
            handle.write(f"Person-days with acquisition: {_format_count(scalar_total)}\n")
        if not calibration_window_new_infections_df.empty:
            handle.write(
                _render_table_with_alignment(
                    calibration_window_new_infections_df,
                    left_columns={"Bacteria"},
                )
            )
            handle.write("\n\n")
        else:
            handle.write("(Per-bacterium acquisition vector unavailable or incomplete)\n\n")

        write_regional_infection_incidence(
            handle,
            regional_incidence_df,
            regional_incidence_unavailable,
            observed_window,
            requested_window=requested_window,
            observed_days=len(year_df),
            source_csv=simulation_csv_path,
            artifact_id=run_identifier,
        )

        if not headline_df.empty:
            headline_display = headline_df.copy()
            sepsis_mask = headline_display["Metric"].str.contains("sepsis", case=False, na=False)
            headline_display.loc[sepsis_mask, "Metric"] = (
                headline_display.loc[sepsis_mask, "Metric"] + " (4)"
            )
            abx_mask = headline_display["Metric"].str.contains("antibiotics", case=False, na=False)
            headline_display.loc[abx_mask, "Metric"] = (
                headline_display.loc[abx_mask, "Metric"] + " (2)"
            )
            deaths_mask = headline_display["Metric"].str.contains("Infection deaths", case=False, na=False)
            headline_display.loc[deaths_mask, "Metric"] = (
                headline_display.loc[deaths_mask, "Metric"] + " (1)"
            )
            incidence_mask = headline_display["Metric"].str.contains("Incidence of bacterial", case=False, na=False)
            headline_display.loc[incidence_mask, "Metric"] = (
                headline_display.loc[incidence_mask, "Metric"] + " (3)"
            )
            handle.write("Headline Metrics\n")
            handle.write(headline_display.to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
            handle.write("\n\n")
        else:
            handle.write("Headline Metrics\n(no metrics configured)\n\n")

        if not testing_summary_df.empty:
            handle.write(f"Testing Summary ({calibration_window_title})\n")
            handle.write(
                testing_summary_df.to_string(
                    index=False,
                    float_format=lambda x: f"{x:,.2f}",
                    na_rep="---",
                )
            )
            handle.write("\n\n")
        else:
            handle.write(
                f"Testing Summary ({calibration_window_title})\n"
                "(no testing metrics available)\n\n"
            )

        if not bacteria_burden_df.empty:
            # Flag bacteria where infection rate is >2× or <0.5× the target
            def _flag_bacteria_name(row: pd.Series) -> str:
                name = row["Bacteria"]
                target = row.get("Infection target (%)", np.nan)
                sim = row.get("Infection simulation (%)", np.nan)
                if pd.notna(target) and pd.notna(sim) and target > 0 and sim > 0:
                    if abs(np.log(sim / target)) > np.log(2):
                        return f"{name} *"
                return name

            flagged_df = bacteria_burden_df.copy()
            flagged_df["Bacteria"] = flagged_df.apply(_flag_bacteria_name, axis=1)

            infection_cols = [
                "Bacteria",
                "Infection target (%)",
                "Infection simulation (%)",
                "Infections <5yr (%)",
                "Infections 65+ (%)",
                "Hospital Acquired (%)",
                "Hospital Acquired target (%)",
                "Carriage target (%)",
                "Carriage simulation (%)",
                "Microbiome Resistance Prevalence (%)",
            ]
            mortality_cols = [
                "Bacteria",
                "Deaths target (millions)",
                "Deaths simulation (millions)",
                "Mortality <5yr (%)",
                "Mortality 65+ (%)",
                "Mortality Hospital Acquired (%)",
            ]

            handle.write("Bacteria Burden Benchmarks — Infections & Carriage (percent of world population) (5)(6)\n")
            handle.write(
                flagged_df[infection_cols].to_string(
                    index=False,
                    float_format=lambda x: f"{x:,.4f}",
                    na_rep="-",
                )
            )
            handle.write("\n* infection rate >2× or <0.5× target\n\n")

            mortality_display_df = flagged_df[
                ~flagged_df["Bacteria"].apply(_is_infection_death_excluded_bacteria)
            ].copy()
            handle.write("Bacteria Burden Benchmarks — Mortality (7)\n")
            handle.write(
                mortality_display_df[mortality_cols].to_string(
                    index=False,
                    float_format=lambda x: f"{x:,.4f}",
                    na_rep="-",
                )
            )
            handle.write(
                "\nNote: deaths per bacterium are counted per pathogen involved in each death,"
                " so polymicrobial cases appear multiple times and the sum exceeds the"
                " headline infection-death total. H. pylori and MDR-TB are excluded from"
                " the displayed per-bacterium mortality table and from the headline"
                " infection-death total."
            )
            handle.write("\n\n")
        else:
            handle.write("Bacteria Burden Benchmarks\n(no bacteria burden metrics available)\n\n")
            
        locus_df = context.get("resistance_incidence_locus_df")
        if locus_df is not None and not locus_df.empty:
            hosp_col = "Hospital any-R (%)"
            comm_col = "Community any-R (%)"
            sim_col = "Sim H:C ratio"
            tgt_col = "Target H:C ratio"
            inf_col = "Total New Infections"
            valid_mask = locus_df[hosp_col].notna() & locus_df[comm_col].notna()
            valid_locus = locus_df.loc[valid_mask]
            if not valid_locus.empty:
                mean_hosp_r = valid_locus[hosp_col].mean()
                mean_comm_r = valid_locus[comm_col].mean()
                # Compute infection-weighted mean |ln(sim/target)| inline
                hc_valid = []
                for _, row in locus_df.iterrows():
                    sr, tr, ni = row.get(sim_col), row.get(tgt_col), row.get(inf_col, 0.0)
                    if (sr is not None and tr is not None
                            and np.isfinite(sr) and np.isfinite(tr)
                            and sr > 0 and tr > 0 and ni > 0):
                        hc_valid.append((abs(np.log(sr / tr)), float(ni)))
                weighted_log = (
                    sum(d * w for d, w in hc_valid) / sum(w for _, w in hc_valid)
                    if hc_valid else np.nan
                )
                handle.write("Resistance Locus Summary (hospital vs community)\n")
                handle.write(f"- Mean hospital any-R: {mean_hosp_r:.2f}%\n")
                handle.write(f"- Mean community any-R: {mean_comm_r:.2f}%\n")
                if np.isfinite(weighted_log):
                    handle.write(f"- H:C fit |ln(sim/target)|, infection-weighted: {weighted_log:.2f}\n")
                handle.write(
                    "- Note: H:C any-R targets are expert-informed structural benchmarks, "
                    "not direct harmonised empirical estimates.\n"
                )
            handle.write("\n")
            # Full per-bacteria locus table
            handle.write("Resistance Incidence Locus (per-drug hospital vs community resistance gap)\n")
            handle.write(locus_df.to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
            handle.write("\n\n")
            # Resistance Locus Fit Summary
            _write_resistance_locus_fit_summary(handle, locus_df)
            handle.write("\n")

        serious_locus_df = context.get("serious_resistance_locus_df")
        if serious_locus_df is not None and not serious_locus_df.empty:
            s_overall_col = "Overall Serious-R (%)"
            s_hosp_col = "Hospital Serious-R (%)"
            s_comm_col = "Community Serious-R (%)"
            s_sim_col = "Sim H:C ratio"
            s_tgt_col = "Target H:C ratio"
            s_inf_col = "Total New Infections"
            s_valid_mask = serious_locus_df[s_hosp_col].notna() & serious_locus_df[s_comm_col].notna()
            s_valid = serious_locus_df.loc[s_valid_mask]
            if not s_valid.empty:
                s_mean_overall = (
                    s_valid[s_overall_col].mean()
                    if s_overall_col in serious_locus_df.columns
                    else np.nan
                )
                s_mean_hosp = s_valid[s_hosp_col].mean()
                s_mean_comm = s_valid[s_comm_col].mean()
            s_hc_valid = []
            for _, row in serious_locus_df.iterrows():
                sr, tr, ni = row.get(s_sim_col), row.get(s_tgt_col), row.get(s_inf_col, 0.0)
                if (sr is not None and tr is not None
                        and np.isfinite(sr) and np.isfinite(tr)
                        and sr > 0 and tr > 0 and ni > 0):
                    s_hc_valid.append((abs(np.log(sr / tr)), float(ni)))
            s_weighted_log = (
                sum(d * w for d, w in s_hc_valid) / sum(w for _, w in s_hc_valid)
                if s_hc_valid else np.nan
            )
            handle.write("Serious Resistance Locus Summary (hospital vs community)\n")
            if not s_valid.empty:
                if np.isfinite(s_mean_overall):
                    handle.write(f"- Mean overall serious-R: {s_mean_overall:.2f}%\n")
                handle.write(f"- Mean hospital serious-R: {s_mean_hosp:.2f}%\n")
                handle.write(f"- Mean community serious-R: {s_mean_comm:.2f}%\n")
                if np.isfinite(s_weighted_log):
                    handle.write(
                        "- Distance from the shared any-R H:C benchmark |ln(sim/benchmark)|, "
                        f"infection-weighted: {s_weighted_log:.2f} (context, not a fit)\n"
                    )
            # Figure 7 requires the Target H:C ratio column, so the table keeps it.
            handle.write(
                "- Note: no marker-drug H:C target is available. Target H:C ratio in the table "
                "below repeats the expert-informed any-R benchmark as shared context.\n"
            )
            handle.write(
                "- H. pylori and TB contribute treatment exposure only. Their reserved "
                "organism slots are excluded from clinical comparisons.\n"
            )
            handle.write("\n")
            handle.write("Serious Resistance Locus (marker-drug hospital vs community resistance gap)\n")
            handle.write(serious_locus_df.to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
            handle.write("\n\n")

        if not syndrome_df.empty:
            handle.write("Syndrome Incidence Breakdown\n")
            handle.write(syndrome_df.to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
            handle.write("\n\n")

        _write_scoped_death_reporting(handle, scoped_death_tables)

        _write_bacterium_region_death_counts(
            handle,
            bacterium_region_deaths_display,
            (
                str(bacterium_region_deaths_unavailable)
                if bacterium_region_deaths_unavailable
                else None
            ),
            requested_window=requested_window,
            observed_window=observed_window,
            observed_days=len(year_df),
            window_years=window_years,
            scale_factor=scale_factor,
            source_csv=simulation_csv_path,
            artifact_id=run_identifier,
        )

        _write_metric_fit_summary(
            handle,
            "Infection Incidence Fit Summary",
            bacteria_burden_df,
            "Infection target (%)",
            "Infection simulation (%)",
            "percentage points",
            "%",
        )

        _write_metric_fit_summary(
            handle,
            "Microbiome Carriage Fit Summary",
            bacteria_burden_df,
            "Carriage target (%)",
            "Carriage simulation (%)",
            "percentage points",
            "%",
        )

        _write_metric_fit_summary(
            handle,
            "Infection Deaths Fit Summary",
            bacteria_burden_df,
            "Deaths target (millions)",
            "Deaths simulation (millions)",
            "millions",
            "%",
        )

        _write_calibration_score_summary(handle, calibration_score)

        # The reserve group overlaps these classes and is kept out of the share table.

        if not drug_class_history_df.empty:
            drug_history_display = drug_class_history_df.copy()
            if "Share 2025 (%)" in drug_history_display.columns and "Target 2025 (%)" in drug_history_display.columns:
                insert_pos = drug_history_display.columns.get_loc("Target 2025 (%)")
                drug_history_display.insert(
                    insert_pos + 1,
                    "\u0394 2025",
                    drug_history_display["Share 2025 (%)"] - drug_history_display["Target 2025 (%)"],
                )
            handle.write("Drug Class Share History (simulation drug-day % vs. target %) (8)\n")
            handle.write(
                drug_history_display.to_string(
                    index=False,
                    float_format=lambda x: f"{x:,.2f}",
                    na_rep="---",
                )
            )
            handle.write("\n\n")
        else:
            handle.write(
                "Drug Class Share History\n(no historical share targets configured or data available)\n\n"
            )

        sim_overall, target_overall, combo_count = overall_resistance
        handle.write("Overall Infection Resistance\n")
        window_display = resistance_window_label
        if resistance_expanded_label and resistance_expanded_label != resistance_window_label:
            window_display = f"{resistance_window_label} (expanded: {resistance_expanded_label})"
        handle.write(f"Observation window for resistance metrics: {window_display}\n")
        if combo_count > 0:
            handle.write(f"Combinations included: {combo_count}\n")
        else:
            handle.write("No eligible bacteria/drug combinations with defined targets\n")

        handle.write(
            "H. pylori and TB have no explicit infection outcomes. Rifampicin is excluded "
            "from resistance fit metrics. Listeria monocytogenes is also excluded because its very "
            "low infection incidence yields unstable resistance percentages at simulation scale.\n"
        )
        handle.write(
            "These fit metrics average over bacteria/drug combinations, whereas the microbiome "
            "benchmarks below describe the share of the total population carrying any resistant "
            "microbiome.\n"
        )

        def _format_abs_delta(value: Optional[float]) -> str:
            return f"{value:,.2f}" if value is not None else "n/a"

        handle.write(
            "Overall Resistance Fit (mean |Δ| in percentage points;\n"
            "  Mean |Δ√%| is mean |sqrt(sim%) − sqrt(target%)| on 0-100 scale,\n"
            "  down-weighting high-prevalence errors relative to low-prevalence ones)\n"
        )
        if not resistance_component_df.empty:
            component_display_df = resistance_component_df.copy()
            if "Combinations counted" in component_display_df.columns:
                component_display_df["Combinations counted"] = (
                    component_display_df["Combinations counted"].astype("Int64")
                )
            handle.write(
                component_display_df.to_string(
                    index=False,
                    float_format=lambda x: f"{x:,.2f}",
                    na_rep="---",
                )
            )
            handle.write("\n")
        else:
            handle.write("(insufficient overlapping bacteria/drug combinations)\n")

        handle.write(
            "- Weighted overall delta (3× infection + 1× resistant-level): "
            f"{_format_abs_delta(resistance_fit_metrics['weighted_overall_abs_delta'])}\n"
        )
        handle.write(
            "- Weighted overall delta, √% scale (3× infection + 1× resistant-level): "
            f"{_format_abs_delta(resistance_fit_metrics['weighted_overall_sqrt_abs_delta'])}\n\n"
        )

        regional_table = context.get("regional_resistance_df")
        if not isinstance(regional_table, pd.DataFrame):
            regional_table = pd.DataFrame()
        regional_unavailable = context.get("regional_resistance_unavailable")
        _write_regional_resistance_summary(
            handle,
            regional_table,
            str(regional_unavailable) if regional_unavailable else None,
            str(context.get("calibration_window_label") or resistance_window_label),
        )

        handle.write("Per-Bacteria Mean |simulation - target| (percentage points)\n")
        bacteria_table_text = _render_table_with_alignment(
            bacteria_gap_df,
            left_columns={"Bacteria"},
        )
        if bacteria_table_text:
            handle.write(bacteria_table_text + "\n\n")
        else:
            handle.write("(no eligible bacteria/drug combinations)\n\n")

        handle.write("Per-Drug Mean |simulation - target| (percentage points)\n")
        drug_table_text = _render_table_with_alignment(
            drug_gap_df,
            left_columns={"Drug"},
        )
        if drug_table_text:
            handle.write(drug_table_text + "\n\n")
        else:
            handle.write("(no eligible drug combinations)\n\n")

        if not microbiome_df.empty:
            handle.write("Microbiome Resistance — Simulation Output (9)\n")
            handle.write(microbiome_df.to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
            handle.write("\n\n")
        else:
            handle.write("Microbiome Resistance — Simulation Output\n(no microbiome metrics configured or available)\n\n")

        if not resistance_df.empty:
            resistance_display_df = resistance_df.copy()
            resistance_display_df["Note"] = resistance_display_df["Note"].fillna("")
            resistance_display_df.drop(
                columns=[
                    RESISTANCE_DELTA_COL,
                    "Average resistant delta",
                    *RESISTANCE_INCLUDED.values(),
                ],
                errors="ignore",
                inplace=True,
            )

            class_lookup = _build_drug_class_lookup(targets.drug_class_targets)
            max_defined_order = max((order for order, _ in class_lookup.values()), default=-1)
            default_class_order = max_defined_order + 1

            def _resolve_class(drug_value: object) -> Tuple[int, str]:
                if isinstance(drug_value, str) and drug_value.strip():
                    slug = _normalize_drug_slug(drug_value)
                else:
                    slug = ""
                return class_lookup.get(slug, (default_class_order, DEFAULT_DRUG_CLASS_LABEL))

            class_assignments = resistance_display_df["Drug"].apply(_resolve_class)
            resistance_display_df["Drug class"] = class_assignments.map(lambda item: item[1])
            resistance_display_df["__class_order"] = class_assignments.map(lambda item: item[0])
            resistance_display_df.sort_values(
                by=["Bacteria", "__class_order", "Drug"],
                kind="mergesort",
                inplace=True,
            )
            resistance_display_df.drop(columns="__class_order", inplace=True)

            if "Drug class" in resistance_display_df.columns:
                cols = resistance_display_df.columns.tolist()
                drug_index = cols.index("Drug") if "Drug" in cols else None
                class_index = cols.index("Drug class")
                if drug_index is not None and class_index != drug_index + 1:
                    cols.insert(drug_index + 1, cols.pop(class_index))
                    resistance_display_df = resistance_display_df.loc[:, cols]

            def _format_numeric_value(value: object, zero_decimals: bool) -> str:
                if value is None or (isinstance(value, float) and pd.isna(value)):
                    return "---"
                if isinstance(value, str):
                    return value
                numeric_value = float(value)
                if zero_decimals:
                    return f"{numeric_value:,.0f}"
                return f"{numeric_value:,.2f}"

            # Apply the note mask in the final sorted order. Format values
            # column by column without rebuilding a mixed row for every cell.
            hidden = ["negligible potency" in str(note).lower() for note in resistance_display_df["Note"]]

            for column in resistance_display_df.columns:
                if column in {"Bacteria", "Drug", "Drug class", "Note"}:
                    continue
                counts = "person-days" in column.lower() or "carrier-days" in column.lower()
                resistance_display_df[column] = [
                    "---" if suppress else _format_numeric_value(value, counts)
                    for value, suppress in zip(resistance_display_df[column], hidden, strict=True)
                ]

            resistance_display_df.rename(
                columns={
                    RESISTANCE_SIM_COL: "Inf sim (%)",
                    RESISTANCE_TARGET_COL: "Inf target (%)",
                    "Average resistant simulation": "Avg sim (%)",
                    "Average resistant target": "Avg target (%)",
                    "Microbiome simulation": "Micro sim (%)",
                    "Infected person-days": "Inf days",
                    "Resistant person-days": "Res days",
                    "Microbiome carrier-days": "Carrier days",
                    "Drug class": "Class",
                    "Note": "Flags",
                },
                inplace=True,
            )

            handle.write("Resistance Benchmarks (percent resistant) (10)\n")
            handle.write(
                _render_table_with_alignment(
                    resistance_display_df,
                    left_columns={"Bacteria", "Class", "Drug", "Flags"},
                )
            )
            handle.write("\n")
        else:
            handle.write("Resistance Benchmarks\n(no overlapping bacteria/drug targets found)\n")

        # Footnotes
        handle.write("\n---\nFootnotes\n\n")
        handle.write(
            "(1) Infection deaths target: 7.7 million deaths associated with 33 bacterial\n"
            "    pathogens (GBD 2019; published 95% uncertainty interval 5.7-10.2 million).\n"
            "    The published central estimate is used unchanged as a pragmatic benchmark for\n"
            "    the model's 2025 output rather than applying a small, precision-implying scope\n"
            "    adjustment. The simulation numerator counts person-level sepsis-related plus\n"
            "    non-sepsis infection deaths with at least one contributing infection other than\n"
            "    H. pylori or MDR-TB; concurrent excluded infections do not remove an otherwise\n"
            "    in-scope death. The model organism set and taxonomic resolution differ slightly\n"
            "    from the GBD 33-pathogen analysis, and the source estimate is for 2019. These\n"
            "    differences are documented as interpretation limits. The target is not an\n"
            "    estimate of deaths attributable to antimicrobial resistance.\n"
        )
        handle.write(
            "\n(2) Antibiotic use target: 100 million people on antibiotics on an average day.\n"
            "    This target was revised downward because Klein et al. (2018, PNAS 115:E3463-E3470)\n"
            "    is fundamentally a consumption paper reporting DDDs from sales data, not a direct\n"
            "    count of unique people on treatment on an average day. Treating DDD totals as daily\n"
            "    users tends to overstate person-prevalence because prescribed daily doses vary by\n"
            "    drug and syndrome, some regimens exceed 1 DDD/day, and sales volumes include leakage\n"
            "    from wastage, stock buffering, and non-human channels. Browne et al. (2021, Lancet\n"
            "    Planetary Health 5:e893-e904) estimated 14.3 DDDs per 1,000 inhabitants per day\n"
            "    globally in 2018 (95% uncertainty interval 13.2-15.6), which implies roughly 117\n"
            "    million DDD-equivalents/day at a world population of 8.2 billion. WHO describes\n"
            "    DDDs per 1,000 inhabitants per day as only a rough proxy for people treated; unique\n"
            "    daily users should sit below that DDD total in a person-based model. The\n"
            "    revised 100 million target therefore treats antibiotic prevalence as a pragmatic\n"
            "    person-day calibration benchmark rather than a literal transcription of DDD-based\n"
            "    consumption. It is not a published unique-user estimate.\n"
        )
        handle.write(
            "\n(3) Bacterial infection incidence target: 20% of the world population per year,\n"
            "    with a provisional range of 15-30%. The 40 historical references sum to 19.8364%\n"
            "    annually. Organism totals count episodes. The headline counts a person once\n"
            "    per acquisition day. The 20% benchmark is provisional pending recalibration.\n"
        )
        handle.write(
            "\n(4) Sepsis target: 70 million incident cases per year (bacterial sepsis only),\n"
            "    with a derived plausible range of 50-100 million. The GBD 2021 Global Sepsis\n"
            "    Collaborators (2025, Lancet Global Health 13:e2013-e2026) estimated 166 million\n"
            "    all-cause sepsis cases in 2021 (95% uncertainty interval 135-201 million). That\n"
            "    estimate includes sepsis outside this bacteria-only model's scope, including\n"
            "    viral, fungal, and parasitic sepsis and the wider burden of sepsis complicating\n"
            "    non-infectious disease. The 70 million target and 50-100 million range are thus\n"
            "    explicit model-scope assumptions informed by GBD, not a published GBD bacterial-\n"
            "    sepsis point estimate or 95% uncertainty interval. The 2021 estimate is used as\n"
            "    a pragmatic benchmark for the model's 2025 output.\n"
        )
        handle.write(
            "\n(5) Per-bacteria infection incidence targets sourced primarily from: Antimicrobial\n"
            "    Resistance Collaborators (2022, Lancet 399:629-655, GRAM study) for major\n"
            "    pathogens (E. coli, S. aureus, S. pneumoniae, K. pneumoniae, P. aeruginosa,\n"
            "    A. baumannii, E. faecium, E. faecalis); WHO 2024 STI estimates for N.\n"
            "    gonorrhoeae (~82M/yr), C. trachomatis (~129M/yr), T. pallidum (~8M/yr);\n"
            "    WHO FERG 2021-2025 (Majowicz et al. 2026, Lancet Global Health,\n"
            "    doi:10.1016/j.langlo.2026.103997) for Shigella (~426M), Campylobacter\n"
            "    (~291M), and ETEC (~260M, used as a conservative floor for the model's\n"
            "    broader E. coli category); earlier WHO FERG evidence remains relevant to\n"
            "    non-typhoidal Salmonella and other foodborne targets;\n"
            "    the retired MDR-TB reference is omitted. The M. genitalium incidence anchor\n"
            "    is held out pending review of its denominator and source. Smaller healthcare-\n"
            "    associated pathogens (Citrobacter, Serratia, Stenotrophomonas, Morganella,\n"
            "    Providencia, B. cepacia) use placeholder estimates extrapolated from regional\n"
            "    nosocomial surveillance data with greater uncertainty.\n"
        )
        handle.write(
            "\n(6) Per-bacteria carriage targets sourced from: Human Microbiome Project (HMP,\n"
            "    NIH 2012) for core gut commensals (E. coli ~95%, B. fragilis ~85%,\n"
            "    E. faecalis ~80%). S. epidermidis ~95% is a skin-carriage\n"
            "    benchmark. Other sources include Wertheim et al. (2005, Lancet Infect\n"
            "    Dis 5:751-762) for S. aureus nasal carriage (~20-30%); Bogaert et al. (2004,\n"
            "    Lancet Infect Dis 4:144-154) for S. pneumoniae nasopharyngeal carriage\n"
            "    (~35% population-weighted average); CDC GBS screening guidelines for S.\n"
            "    agalactiae (~25% vaginal/rectal colonization). K. pneumoniae gut carriage\n"
            "    (20%) from Gorrie et al. (2017, PNAS 114:7655-7660) and regional point-\n"
            "    prevalence surveys. Neither H. pylori nor TB generates carriage. Their\n"
            "    reserved rows do not enter these comparisons. STIs use one infection record,\n"
            "    with age-specific prevalence reported separately. Legacy STI carriage and mortality\n"
            "    targets and syphilis resistance targets are excluded from scoring.\n"
        )
        handle.write(
            "\n(7) Per-bacteria mortality targets use the GBD 2019 33-pathogen central\n"
            "    estimates and published 95% uncertainty intervals where definitions align.\n"
            "    Broader GBD categories are allocated or used as proxies where model\n"
            "    taxonomies differ; organisms outside that study retain explicitly labelled\n"
            "    review-informed estimates. Enterobacter spp is divided between the model's\n"
            "    non-cloacae and separately modelled E. cloacae rows using their previous\n"
            "    7:4 target ratio. Bacterium-specific model death counters are non-additive\n"
            "    in polymicrobial deaths and should not be summed to reconstruct the\n"
            "    person-level headline. H. pylori and MDR-TB are excluded from the\n"
            "    bacterium-specific mortality table and mortality score. Each active\n"
            "    bacterium is counted for sepsis, other infection and drug toxicity deaths,\n"
            "    even if another illness caused the death. The separate STI summary also\n"
            "    includes background deaths and shows the cause breakdown.\n"
        )
        handle.write(
            "\n(8) Drug class share targets are derived from multiple surveillance sources.\n"
            "    The 100 million daily users and class shares are provisional historical references.\n"
            "    The frozen rifamycin target excludes the new TB exposure from its rationale and\n"
            "    is omitted from scoring. The coverage scenarios below do not alter the full totals.\n"
            "    Shares use all 61 eligible antibiotics. Nalidixic acid contributes to the quinolone\n"
            "    group (J01M) and the total drug-days. Each concurrent drug counts separately.\n"
            "    The model's 17-drug reserve group is separate from the WHO AWaRe categories.\n"
            "    ECDC ESAC-Net (European Surveillance of Antimicrobial Consumption, annual reports,\n"
            "    esac-net.europa.eu) provides class-level DDD/1000/day breakdowns for 30 EU/EEA\n"
            "    countries. Klein et al. (2018, PNAS 115:E3463-E3470) provided global class-level\n"
            "    consumption from IQVIA pharmaceutical sales data across 76 countries. WHO AWaRe\n"
            "    classification reports (2019-2023) confirm Access-group antibiotics (penicillins,\n"
            "    beta-lactam combinations, older cephalosporins, sulfonamides, nitrofurans,\n"
            "    tetracyclines) account for ~60% of global consumption, Watch-group drugs\n"
            "    (fluoroquinolones, macrolides, 3G cephalosporins) ~30%, and Reserve drugs <1%.\n"
            "    Van Boeckel et al. (2014, Lancet Infect Dis 14:742-750) provided additional\n"
            "    global class breakdowns. Historical targets (2000, 1975, 1950) are interpolated\n"
            "    from class introduction dates and early adoption curves.\n"
        )
        handle.write(
            "\n(9) Microbiome resistance simulation output (not calibrated). The simulation\n"
            "    tracks whether each individual carries ANY resistant mechanism in their\n"
            "    microbiome for each bacteria/drug combination. No reliable external targets\n"
            "    exist for this \"any resistance\" definition: surveillance data measures\n"
            "    resistance of cultured clinical isolates (dominant strain), while the\n"
            "    simulation counts any mechanism present. Forslund et al. (2013, Nature\n"
            "    Commun 4:2151) found resistance genes in virtually all human gut\n"
            "    metagenomes, suggesting the true \"any resistance\" proportion is 80-100%.\n"
            "    These values are presented for information only and are excluded from the\n"
            "    calibration score.\n"
        )
        handle.write(
            "\n(10) Resistance targets are benchmarks, not measured observations for every pair.\n"
            "     The reviewed resistance_targets_v2 table and source register document each\n"
            "     component's eligibility and provenance. See the AMR report guide linked\n"
            "     from the README. Fifteen former prevalence targets were withdrawn. Where\n"
            "     no value is assigned, the reference is missing. Three T. pallidum zeros\n"
            "     are explicit structural priors.\n"
            "     V3 excludes topical-only retapamulin from drug use and resistance comparisons.\n"
            "     Fusidic acid represents systemic use.\n"
            "     Inf sim (%) measures active-infection person-days with any_r > 0. Avg target\n"
            "     (%) is a conditional model-scale level among positives. Flags distinguish\n"
            "     exclusions from the prevalence and conditional scores. Negligible potency\n"
            "     suppresses display of numeric fields for that pair.\n"
        )
        handle.write(
            "\n(11) Some pair-specific resistance targets may not be exactly reproducible under\n"
            "     the current model structure, especially where data suggest differences between\n"
            "     closely related drugs that share the same modeled mechanism pathways. These\n"
            "     residual mismatches are accepted unless sustained evidence supports adding a\n"
            "     corresponding mechanistic distinction to the model.\n"
        )
        handle.write(
            "\n(12) Mechanism applicability is no longer duplicated in this summary table. The\n"
            "     authoritative bacteria/drug/mechanism logic is defined in src/rules/mod.rs\n"
            "     via mechanism_applies_to_drug(...).\n"
        )

        from .external_treatment import write_summary
        write_summary(handle, year_df, (targets.drug_class_targets or {}).get("classes", []))
        sti_treatment.write_summary(handle, df)
        bone_joint.write_summary(handle, df, _ordered_bacteria_slugs_from_columns(df))
        cdi.write_summary(handle,df)
        organisms = _ordered_bacteria_slugs_from_columns(df)
        bloodstream.write_summary(handle, df, organisms)
        episode_pathways.write_summary(handle, df, organisms, targets.world_population)

    return output_path

def get_resistance_benchmark_table(
    config: Optional[PlotConfig] = None,
) -> Optional[Dict[str, object]]:
    """Return resistance benchmark table and related metadata for plotting."""

    try:
        context = _gather_calibration_context(config, resistance_only=True)
    except CalibrationWindowNotReached:
        # The plotting callers already label this panel unavailable. Never
        # substitute another period or suppress a failed summary request.
        return None
    if context is None:
        return None

    resistance_df = context.get("resistance_df")
    if not isinstance(resistance_df, pd.DataFrame):
        resistance_df = pd.DataFrame()

    window_label_obj = context.get("resistance_window_label")
    expanded_label_obj = context.get("resistance_expanded_label")

    window_label = str(window_label_obj) if window_label_obj not in (None, "") else ""
    expanded_label = str(expanded_label_obj) if expanded_label_obj not in (None, "") else ""

    targets = context.get("targets")
    return {
        "data": resistance_df,
        "window_label": window_label,
        "expanded_label": expanded_label,
        "target_year": targets.target_year if isinstance(targets, CalibrationTargets) else None,
    }


def get_bacteria_burden_table(
    config: Optional[PlotConfig] = None,
) -> Optional[Dict[str, object]]:
    context = _gather_calibration_context(config)
    if context is None:
        return None

    burden_df = context.get("bacteria_burden_df")
    if not isinstance(burden_df, pd.DataFrame):
        burden_df = pd.DataFrame()

    targets = context.get("targets")
    world_population = None
    target_year = None
    if isinstance(targets, CalibrationTargets):
        world_population = targets.world_population
        target_year = targets.target_year

    return {
        "data": burden_df,
        "target_year": target_year,
        "world_population": world_population,
    }


def main(argv=()) -> int:
    """Write a calibration snapshot for the specified run."""
    parser = argparse.ArgumentParser(
        description="Write an AMR calibration summary for one simulation CSV.",
        allow_abbrev=False,
    )
    parser.add_argument("--simulation-csv", type=Path, required=True, help="Path to simulation_summary_<id>.csv.")
    parser.add_argument("--output-dir", type=Path, help="Destination for the summary and tables.")
    args = parser.parse_args(argv)
    # Only the default output directory is relative to the source checkout.
    config = PlotConfig(
        simulation_csv=args.simulation_csv,
        output_dir=args.output_dir or REPO_ROOT / PlotConfig().output_dir,
    )
    try:
        run_id = standalone_run_id(args.simulation_csv)
        output = generate_calibration_summary(config, expected_run_id=run_id)
        if output is None or not output.is_file() or not output.stat().st_size:
            print(f"No calibration summary was written for {config.simulation_csv}.", file=sys.stderr)
            return 1
    except (OSError, ValueError, RuntimeError, KeyError) as error:
        print(f"Calibration summary failed for {config.simulation_csv} — {error}", file=sys.stderr)
        return 1
    print(f"Calibration summary written to {output}")
    return 0


__all__ = [
    "CalibrationWindowError",
    "CalibrationWindowNotReached",
    "generate_calibration_summary",
    "get_resistance_benchmark_table",
    "get_bacteria_burden_table",
    "main",
]


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
