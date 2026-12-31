#!/usr/bin/env python3
"""Generate selected plots and a calibration snapshot from one simulation CSV.

Use ``python -m amr_simulation_output_analysis.amr_analysis --help`` for the
standalone and Job Runner arguments. Importing this module must leave the
caller’s directory and logging configuration alone.
"""

import argparse
import gc
import logging
from pathlib import Path
import sys
import time as _time

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if not __package__:
    sys.path.insert(0, str(PROJECT_ROOT))

if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")

from amr_simulation_output_analysis import PlotConfig, create_all_plots
from amr_simulation_output_analysis.cache_provenance import SourceChangedError
from amr_simulation_output_analysis.calibration_summary import (
    CalibrationWindowError,
    CalibrationWindowNotReached,
    generate_calibration_summary,
)
from amr_simulation_output_analysis.config import STANDALONE_DETAIL_PLOTS
from amr_simulation_output_analysis.data_loader import batch_frames
from amr_simulation_output_analysis.node_analysis_protocol import NodePaths, csv_rechecks, run_node_analysis
from amr_simulation_output_analysis.plot_provenance import NativeInputError, standalone_plot_source
from amr_simulation_output_analysis.regional_overlap import regional_overlap
from amr_simulation_output_analysis.plotting.detail_plots import (
    DETAIL_PLOT_REGISTRY, capture_detail_results,
)


def check_system_memory():
    """Check available system memory and warn if it may be insufficient."""
    try:
        import psutil
        mem = psutil.virtual_memory()
        available_gb = mem.available / (1024**3)
        total_gb = mem.total / (1024**3)
        print(f"System memory: {available_gb:.1f} GiB available / {total_gb:.1f} GiB total")

        if available_gb < 8:
            print("[WARN] Less than 8 GiB of RAM available.")
            print("Large reports may need more memory. Close other applications or use a larger machine.")
            return False
        return True
    except ImportError:
        return True


def main(argv=()):
    """Run the plot and calibration snapshot workflows."""
    argv = tuple(sys.argv[1:] if argv is None else argv)
    invocation_dir = Path.cwd()
    option_names = [value.partition("=")[0] for value in argv if value.startswith("--")]
    runner_options = {"--csv", "--cache-dir", "--profile", "--detail", "--no-grouped", "--no-summary"}
    parser = argparse.ArgumentParser(
        description="For a standalone run, pass --simulation-csv PATH and optionally --output-dir DIR. Job Runner supplies --csv and its own options.",
        argument_default=argparse.SUPPRESS,
        allow_abbrev=False,
    )
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument(
        "--simulation-csv", type=Path, metavar="PATH",
        help="Path to simulation_summary_<id>.csv. Keep the matching manifest and companion files beside it.",
    )
    parser.add_argument(
        "--output-dir", type=Path, metavar="PATH",
        help="Directory for plots and the calibration snapshot.",
    )
    parser.add_argument(
        "--legacy-v1", action="store_true",
        help="Show discontinued fields only for a CSV known to come from the earlier engine.",
    )
    inputs.add_argument("--csv", metavar="PATH", help="Runner-selected native summary CSV.")
    parser.add_argument("--cache-dir", type=Path, metavar="PATH", help="Runner-owned cache directory.")
    parser.add_argument("--profile", choices=("default", "all"), help="Runner analysis profile.")
    detail_flags = tuple(flag for flag, _, _ in DETAIL_PLOT_REGISTRY)
    parser.add_argument("--detail", action="append", choices=detail_flags, help="Enable a named detail plot.")
    parser.add_argument("--no-grouped", action="store_true", help="Skip the runner's grouped figures.")
    parser.add_argument("--no-summary", action="store_true", help="Skip the runner's calibration snapshot.")
    args = vars(parser.parse_args(argv))
    if "csv" in args:
        if "legacy_v1" in args:
            parser.error("--legacy-v1 is only available with --simulation-csv")
        singleton_options = (runner_options - {"--detail"}) | {"--output-dir"}
        if any(option_names.count(option) > 1 for option in singleton_options):
            parser.error("Runner options other than --detail may be given only once")
        if not {"output_dir", "cache_dir", "profile"} <= args.keys():
            parser.error("--csv requires --output-dir, --cache-dir and --profile")
        requested = args.get("detail", [])
        if len(requested) != len(set(requested)):
            parser.error("Each --detail value may be selected once")
        try:
            paths = NodePaths.from_cli(args["csv"], args["output_dir"], args["cache_dir"], invocation_dir)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        selection = {
            "enabled": True, "profile": args["profile"], "detail": requested,
            "grouped": not args.get("no_grouped", False),
            "summary": not args.get("no_summary", False), "overlay": False,
        }
        config = PlotConfig.for_node(paths.csv, paths.outputs, selection, detail_flags)
        # Default jobs own a disposable cache. Leave other selections on the
        # persistent path, even if their detail choices happen to match.
        automatic = (selection["profile"] == "default" and not requested
                     and selection["grouped"] and selection["summary"])
        with batch_frames(runner_cache=paths.cache if automatic else None), csv_rechecks(selection["summary"]):
            return run_node_analysis(
                paths, PROJECT_ROOT, config, create_all_plots, generate_calibration_summary,
                selection=selection, unavailable_summary=CalibrationWindowNotReached,
            )
    legacy_v1 = args.pop("legacy_v1", False)
    if args.keys() - {"simulation_csv", "output_dir"}:
        parser.error("Runner options require --csv")
    # Explicit standalone paths are relative to where the command was invoked.
    options = {name: invocation_dir / path for name, path in args.items()}

    print("=== AMR Simulation Analysis - Comprehensive Analysis ===\n")

    # Check system memory before starting
    check_system_memory()

    print("Running comprehensive AMR analysis...")
    try:
        config = PlotConfig(legacy_v1=legacy_v1, **options)
    except (OSError, ValueError, TypeError) as error:
        parser.error(str(error))

    with batch_frames(), regional_overlap(), csv_rechecks():
        return _standalone_reports(config, options["simulation_csv"], legacy_v1)


def _standalone_reports(config, simulation_csv, legacy_v1):
    comprehensive_failed = False
    expected_run_id = None
    detail_results = {}
    try:
        for flag in STANDALONE_DETAIL_PLOTS:
            setattr(config, flag, True)
        with (
            standalone_plot_source(simulation_csv, legacy_v1=legacy_v1) as expected_run_id,
            capture_detail_results() as detail_results,
        ):
            create_all_plots(config)

        # Force garbage collection after all plots are done
        gc.collect()

    except (NativeInputError, SourceChangedError) as error:
        print(f"   [ERROR] {error}")
        print("=== Analysis Incomplete ===")
        print("Calibration snapshot was not generated.")
        return 1
    except MemoryError:
        comprehensive_failed = True
        print("\n   [ERROR] OUT OF MEMORY!")
        print("   Retry the same input on a machine with more available memory.")
        print("   Keep the complete time series for the calibration window.")
        gc.collect()
    except Exception as e:  # noqa: BLE001 - top-level CLI
        comprehensive_failed = True
        print(f"   [ERROR] Error: {e}\n")
        gc.collect()  # Clean up on error too

    calibration_window_failed = False
    calibration_summary_missing = False
    summary_path = None
    try:
        _t_cal = _time.time()
        if expected_run_id is None:
            summary_path = generate_calibration_summary(config)
        else:
            summary_path = generate_calibration_summary(config, expected_run_id=expected_run_id)
        print(f"[TIME] Calibration summary took {_time.time() - _t_cal:.1f} seconds")
        if summary_path is not None and Path(summary_path).is_file() and Path(summary_path).stat().st_size:
            print(f"   [OK] Calibration snapshot written to {summary_path}\n")
        else:
            calibration_summary_missing = True
            print("   [ERROR] Calibration snapshot was not generated.\n")
    except CalibrationWindowError as e:
        calibration_window_failed = True
        print(f"   [ERROR] Calibration snapshot was not generated: {e}\n")
    except Exception as e:  # noqa: BLE001 - top-level CLI
        calibration_summary_missing = True
        print(f"   [ERROR] Error generating calibration snapshot: {e}\n")

    # Summary
    failed = (
        comprehensive_failed
        or calibration_window_failed
        or calibration_summary_missing
    )
    omitted = any(row["status"] != "rendered" for row in detail_results.values())
    if failed:
        print("=== Analysis Incomplete ===")
    elif omitted:
        print("=== Analysis finished with unavailable detail plots ===")
    else:
        print("=== Analysis Complete ===")
    for flag, row in detail_results.items():
        count = len(row["relative_paths"])
        message = row["reason"] or ("1 file" if count == 1 else f"{count} files")
        print(f'Detail plot {flag} ({row["status"]}) - {message}')
    print("Generated outputs:")
    if comprehensive_failed:
        print("\nPlot workflow did not complete; partial outputs may exist.")
    else:
        print(f"\nPlot output directory: {config.output_dir}")
    if calibration_window_failed or calibration_summary_missing:
        print("Calibration snapshot was not generated.")
    return 1 if failed else 0


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s")
    raise SystemExit(main(sys.argv[1:]))
