#!/usr/bin/env python3
"""Compare baseline antibiotic activity retained across runs.

Use the matched activity and potential sums from grouped Figure 6. Do not
combine runs with different activity definitions or organism sets. See
docs/V3_REPORTS.md for replaying older count-based charts.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Dict, List, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from .run_identity import validated_run_artifact_id
    from .utils import ACTIVITY_FIELDS, activity_pairs
except ImportError:
    from run_identity import validated_run_artifact_id
    from utils import ACTIVITY_FIELDS, activity_pairs

SMOOTHING_WINDOW_DAYS = 365
CSV_DIR = Path("amr_simulation_output_analysis_outputs")
PLOT_NAME = "multi_run_activity_r.png"
SUMMARY_NAME = "multi_run_activity_r_summary.png"


_IDENTITY_COLUMNS = {"time_step", "time_in_years", "policy_option", "run_id"}
_ACTIVITY_SUFFIXES = tuple("_" + field for field in ACTIVITY_FIELDS)


def _activity_columns(columns: pd.Index) -> tuple[tuple[str, str], ...]:
    """Keep a single complete family. A treated-person count is not a maximum."""
    for suffix in _ACTIVITY_SUFFIXES:
        selected = pd.Index([
            name for name in columns
            if name.endswith(suffix) and not name.startswith("helicobacter_pylori_")
        ])
        if selected.empty:
            continue
        pairs = activity_pairs(selected)
        if len(pairs) * 2 != len(selected):
            raise ValueError(f"Missing matched activity or maximum column for {suffix[1:]}")
        return tuple(sorted(pairs.values()))
    raise ValueError("No measured activity columns found")


def _compute_overall_ratio(
    df: pd.DataFrame, pairs: tuple[tuple[str, str], ...] | None = None,
    *, expected_run_id: int | None = None,
) -> Tuple[pd.Series, pd.Series]:
    """Return the centered 365-day mean of the baseline retained fraction."""
    if "policy_option" in df:
        df = df.loc[pd.to_numeric(df["policy_option"], errors="coerce").eq(0)]
    if df.empty:
        raise ValueError("No baseline policy 0 observations")
    if "run_id" in df:
        ids = pd.to_numeric(df["run_id"], errors="raise")
        if ids.isna().any() or ids.nunique() != 1:
            raise ValueError("Expected one baseline run per file")
        if expected_run_id is not None and not ids.eq(expected_run_id).all():
            raise ValueError("Baseline run ID differs from the CSV filename")
    if "time_step" in df:
        steps = pd.to_numeric(df["time_step"], errors="raise")
        if (not np.isfinite(steps).all() or not steps.eq(np.floor(steps)).all()
                or not steps.sort_values().diff().iloc[1:].eq(1).all()):
            raise ValueError("Expected consecutive daily time steps")
        years = steps / 365.0
    elif "time_in_years" in df:
        years = pd.to_numeric(df["time_in_years"], errors="raise")
        # Earlier CSVs round elapsed years to three decimals. Allow that
        # rounding on adjacent days without treating a gap as one day.
        intervals = years.sort_values().diff().iloc[1:]
        if not np.isfinite(years).all() or not np.allclose(intervals, 1 / 365, rtol=0, atol=0.001):
            raise ValueError("Expected daily observations in time_in_years")
    else:
        raise ValueError("No time_in_years or time_step column")

    applied, maximum = zip(*(pairs or _activity_columns(df.columns)))
    # Missing observations cannot contribute to either sum as measured zeroes.
    numerator = df[list(applied)].sum(axis=1, skipna=False)
    denominator = df[list(maximum)].sum(axis=1, skipna=False)
    daily = numerator / denominator.where(denominator >= 1e-9)
    order = years.sort_values().index
    smoothed = daily.loc[order].rolling(
        window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True
    ).mean()
    return years.loc[order].reset_index(drop=True), smoothed.clip(upper=1.0).reset_index(drop=True)


def _collect_run_files(csv_dir: Path | None = None, *, recursive: bool = False) -> Dict[str, Path]:
    runs: Dict[str, Path] = {}
    if csv_dir is None:
        csv_dir = CSV_DIR
    if not csv_dir.is_dir():
        raise FileNotFoundError(f"Expected a CSV directory: {csv_dir}")
    search = csv_dir.rglob if recursive else csv_dir.glob
    for path in sorted(search("simulation_summary_*.csv")):
        if not path.is_file():
            continue
        artifact_id = validated_run_artifact_id(path)
        if artifact_id is not None and path.name == f"simulation_summary_{artifact_id}.csv":
            if artifact_id in runs:
                raise ValueError(
                    f"Duplicate run ID {artifact_id} in {runs[artifact_id]} and {path}. "
                    "Choose a directory containing only one copy of each run."
                )
            runs[artifact_id] = path
    if not runs:
        raise FileNotFoundError(f"No simulation_summary_<id>.csv files found in {csv_dir}")
    return runs


def main(argv: Sequence[str] = ()) -> None:
    parser = argparse.ArgumentParser(
        description="Compare baseline retained antibiotic activity for matching simulation CSVs.",
        allow_abbrev=False,
    )
    parser.add_argument(
        "--csv-dir", metavar="DIR", action="append",
        help=f"Directory to search (default: {CSV_DIR}).",
    )
    parser.add_argument(
        "--recursive", action="store_true", help="Include nested directories.",
    )
    parser.add_argument(
        "--output-dir", metavar="DIR", action="append",
        help="Directory for both PNG files (default: the selected CSV directory).",
    )
    args = parser.parse_args(argv)
    for flag, paths in (("--csv-dir", args.csv_dir), ("--output-dir", args.output_dir)):
        if paths is not None and (len(paths) != 1 or not paths[0].strip()):
            parser.error(f"{flag} requires exactly one nonempty path")
    csv_dir = Path(args.csv_dir[0]) if args.csv_dir else CSV_DIR
    output_dir = Path(args.output_dir[0]) if args.output_dir else csv_dir
    run_files = _collect_run_files(csv_dir, recursive=args.recursive)
    if output_dir.is_symlink() or (output_dir.exists() and not output_dir.is_dir()):
        raise ValueError(f"Expected an output directory, not a file or link: {output_dir}")
    for name in (PLOT_NAME, SUMMARY_NAME):
        target = output_dir / name
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise ValueError(f"Expected a regular output file: {target}")

    # Keep both previous plots until the overlay and summary have rendered.
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir.parent, prefix=".activity-") as temporary:
        staged = Path(temporary)
        _render_plots(run_files, staged)
        output_dir.mkdir(exist_ok=True)
        for name in (PLOT_NAME, SUMMARY_NAME):
            (staged / name).replace(output_dir / name)
            print(f"[OK] Saved {output_dir / name}")


def _activity_bands(ratios: np.ndarray) -> np.ndarray:
    """Leave the band blank on days without a measurement in any run."""
    measured = np.isfinite(ratios).any(axis=0)
    bands = np.full((3, ratios.shape[1]), np.nan)
    if measured.any():
        bands[:, measured] = np.nanpercentile(ratios[:, measured], [5, 50, 95], axis=0)
    return bands


def _render_plots(run_files: Dict[str, Path], out_dir: Path) -> None:
    plt.figure(figsize=(12, 7))
    ax = plt.gca()
    time_axis: np.ndarray | None = None
    ratio_matrix: List[np.ndarray] = []

    definition = None
    for run_id, csv_path in run_files.items():
        df = pd.read_csv(
            csv_path,
            usecols=lambda name: name in _IDENTITY_COLUMNS or name.endswith(_ACTIVITY_SUFFIXES),
        )
        try:
            pairs = _activity_columns(df.columns)
            time_years, ratio = _compute_overall_ratio(
                df, pairs, expected_run_id=int(run_id.split("_repeat_", 1)[0]),
            )
            if not ratio.notna().any():
                raise ValueError("No measured activity observations to plot")
        except ValueError as err:
            print(f"Skipping {csv_path}: {err}", file=sys.stderr)
            continue
        if definition is not None and pairs != definition:
            plt.close()
            raise ValueError(f"Different activity fields in {csv_path}. Compare like runs separately.")
        definition = pairs
        ax.plot(time_years, ratio, linewidth=1.0, alpha=0.6, label=f"Run {run_id}")

        years_np = np.asarray(time_years)
        ratio_np = ratio.to_numpy()
        if time_axis is None:
            time_axis = years_np
        elif len(years_np) == len(time_axis) and np.allclose(years_np, time_axis):
            pass
        else:
            print(
                f"[warn] Run {run_id} uses a different time axis; excluding from summary plot"
            )
            continue
        ratio_matrix.append(ratio_np)

    if time_axis is None or not ratio_matrix:
        plt.close()
        raise ValueError("No matching runs contained plottable activity observations")

    ax.set_title("Retained antibiotic activity by baseline run (excluding H. pylori)")
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("Fraction retained (capped at 1)")
    ax.set_ylim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=6, ncol=4, framealpha=0.4)

    plt.tight_layout()
    plt.savefig(out_dir / PLOT_NAME, dpi=200)
    plt.close()

    lower, median, upper = _activity_bands(np.vstack(ratio_matrix))

    plt.figure(figsize=(12, 6))
    ax_summary = plt.gca()
    ax_summary.fill_between(
        time_axis,
        lower,
        upper,
        color="tab:blue",
        alpha=0.25,
        label="90% range (5th–95th)",
    )
    ax_summary.plot(time_axis, median, color="tab:blue", linewidth=2.0, label="Median")
    ax_summary.set_title(
        "Retained antibiotic activity across baseline runs (excluding H. pylori)"
    )
    ax_summary.set_xlabel("Time (years)")
    ax_summary.set_ylabel("Fraction retained (capped at 1)")
    ax_summary.set_ylim(0.0, 1.0)
    ax_summary.grid(True, alpha=0.3)
    ax_summary.legend()
    plt.tight_layout()
    plt.savefig(out_dir / SUMMARY_NAME, dpi=200)
    plt.close()


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (OSError, ValueError) as error:
        sys.exit(f"Multi-run activity plot: {error}")
