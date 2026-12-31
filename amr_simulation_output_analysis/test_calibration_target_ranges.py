import tempfile
import unittest
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from .calibration_target_ranges import FIELDNAMES, VERSION, build_registry, load_target_ranges
from .make_paper_tables import make_calibration_target_range_registry
from . import make_paper_tables as paper


def row(**overrides):
    value = {
        "target_set_version": VERSION, "target_family": "headline",
        "target_key": "metric_a", "target_label": "Metric A", "target_year": 2025,
        "central_value": 10.0, "plausible_lower": 8.0, "plausible_upper": 12.0,
        "unit": "millions", "interval_kind": "derived_plausible_range",
        "provenance_class": "source_informed_transformed", "source_id": "source-a",
        "source_url_or_doi": "https://example.test/a", "range_method": "Explicit supplied range.",
        "rationale": "Synthetic validation fixture.", "last_reviewed": "2026-10-01",
    }
    value.update(overrides)
    return value


class TargetRangeContractTests(unittest.TestCase):
    def write(self, root, rows):
        path = Path(root) / "ranges.csv"
        pd.DataFrame(rows, columns=FIELDNAMES).to_csv(path, index=False)
        return path

    def test_builder_loader_roundtrip_and_point_binding(self):
        with tempfile.TemporaryDirectory() as root:
            source = self.write(root, [row()])
            output = Path(root) / "built.csv"
            expected = {("headline", "metric_a", 2025): (10.0, "millions")}
            build_registry(source, output, expected_year=2025, expected_points=expected)
            loaded = load_target_ranges(
                output, expected_year=2025,
                expected_points=expected,
            )
            self.assertEqual(loaded.loc[0, "plausible_lower"], 8.0)
            self.assertEqual(list(loaded.columns), FIELDNAMES)

    def test_invalid_bounds_values_version_and_semantics_fail_closed(self):
        cases = [
            ({"plausible_lower": 11.0}, "bounds"), ({"plausible_upper": np.inf}, "finite"),
            ({"central_value": "bad"}, "parse"), ({"target_set_version": "v2"}, "version"),
            ({"target_family": "unknown"}, "family"), ({"unit": "people"}, "unit"),
            ({"interval_kind": "confidence"}, "interval"), ({"source_id": ""}, "source_id"),
            ({"last_reviewed": "not-a-date"}, "last_reviewed"),
            ({"target_year": 2026}, "year"),
            ({"unit": "percent", "plausible_upper": 101.0}, "percent"),
            ({"interval_kind": "published_uncertainty_range", "source_url_or_doi": ""}, "published source"),
        ]
        with tempfile.TemporaryDirectory() as root:
            for overrides, label in cases:
                with self.subTest(label=label):
                    path = self.write(root, [row(**overrides)])
                    with self.assertRaises((ValueError, TypeError)):
                        load_target_ranges(path, expected_year=2025)

    def test_duplicate_unknown_missing_key_and_unit_drift_fail(self):
        with tempfile.TemporaryDirectory() as root:
            duplicate = self.write(root, [row(), row()])
            with self.assertRaisesRegex(ValueError, "duplicate"):
                load_target_ranges(duplicate, expected_year=2025)
            normalized_duplicate = self.write(root, [row(), row(target_key="  METRIC_A *")])
            with self.assertRaisesRegex(ValueError, "duplicate"):
                load_target_ranges(normalized_duplicate, expected_year=2025)
            valid = self.write(root, [row()])
            with self.assertRaisesRegex(ValueError, "semantic keys"):
                load_target_ranges(valid, expected_year=2025, expected_points={
                    ("headline", "other", 2025): (10.0, "millions")
                })
            with self.assertRaisesRegex(ValueError, "unit differs"):
                load_target_ranges(valid, expected_year=2025, expected_points={
                    ("headline", "metric_a", 2025): (10.0, "percent")
                })

    def test_missing_empty_and_wrong_columns_fail(self):
        with tempfile.TemporaryDirectory() as root_text:
            root = Path(root_text)
            with self.assertRaises(FileNotFoundError):
                load_target_ranges(root / "missing.csv", expected_year=2025)
            for frame in (
                pd.DataFrame(columns=FIELDNAMES),
                pd.DataFrame([row()]).drop(columns="rationale"),
                pd.DataFrame([row()]).assign(extra="x"),
                pd.DataFrame([row()])[[*reversed(FIELDNAMES)]],
            ):
                path = root / "invalid.csv"
                frame.to_csv(path, index=False)
                with self.assertRaises(ValueError):
                    load_target_ranges(path, expected_year=2025)

    def test_failed_build_preserves_output_and_success_is_deterministic(self):
        with tempfile.TemporaryDirectory() as root_text:
            root = Path(root_text)
            output = root / "built.csv"
            output.write_bytes(b"previous\n")
            invalid = self.write(root, [row(plausible_lower=20.0)])
            with self.assertRaises(ValueError):
                build_registry(invalid, output, expected_year=2025)
            self.assertEqual(output.read_bytes(), b"previous\n")
            valid = self.write(root, [row(target_key="z"), row(target_key="a")])
            build_registry(valid, output, expected_year=2025)
            first = output.read_bytes()
            build_registry(valid, output, expected_year=2025)
            self.assertEqual(output.read_bytes(), first)
            self.assertEqual(pd.read_csv(output)["target_key"].tolist(), ["a", "z"])

    def test_paper_consumer_writes_display_only_registry(self):
        with tempfile.TemporaryDirectory() as root_text:
            root = Path(root_text)
            (root / "supplementary").mkdir()
            make_calibration_target_range_registry(
                {"calibration_target_ranges": pd.DataFrame([row()])}, root
            )
            output = root / "supplementary" / "Calibration_target_plausible_ranges.html"
            text = output.read_text(encoding="utf-8")
            self.assertIn("Metric A", text)
            self.assertIn("Review-informed reference estimates and ranges", text)
            self.assertIn("Derived estimate", text)
            self.assertIn("Derived plausible range", text)
            self.assertIn("do not enter calibration scores", text)
            self.assertIn("not listed remain point-only", text)
            self.assertIn("can differ from the reference values", text)
            self.assertIn("<a href='../index.html'>", text)

    def test_direct_script_and_module_entrypoints_reach_usage(self):
        repo = Path(__file__).resolve().parents[1]
        script = repo / "amr_simulation_output_analysis" / "make_paper_tables.py"
        direct = subprocess.run([sys.executable, "-B", str(script)], cwd=repo, capture_output=True, text=True)
        module = subprocess.run([sys.executable, "-B", "-m", "amr_simulation_output_analysis.make_paper_tables"], cwd=repo, capture_output=True, text=True)
        self.assertEqual(direct.returncode, 1)
        self.assertEqual(module.returncode, 1)
        self.assertIn("Usage:", direct.stdout)
        self.assertIn("Usage:", module.stdout)

    def test_real_main_supports_equals_option_and_requires_point_binding(self):
        with tempfile.TemporaryDirectory() as root_text:
            root = Path(root_text)
            summary = root / "calibration_summary_123456.txt"
            summary.write_text("Calibration Snapshot\nTarget year: 2025\n", encoding="utf-8")
            ranges = self.write(root, [row()])
            points = root / "points.csv"
            pd.DataFrame([{
                "target_family": "headline", "target_key": "metric_a", "target_year": 2025,
                "central_value": 10.0, "unit": "millions",
            }]).to_csv(points, index=False)
            out = root / "paper"
            with ExitStack() as stack:
                stack.enter_context(patch.object(paper, "OUT_DIR", out))
                stack.enter_context(patch.object(paper, "_discover_f1_simulation_csvs", return_value=[]))
                stack.enter_context(patch.object(paper, "_discover_simulation_csvs_with_scale", return_value=[]))
                stack.enter_context(patch.object(paper, "_filter_simulation_csvs_with_columns", return_value=[]))
                for name in dir(paper):
                    if name.startswith("make_") and name != "make_calibration_target_range_registry":
                        stack.enter_context(patch.object(paper, name))
                paper.main([str(summary), f"--target-ranges={ranges}", f"--point-targets={points}"])
                output = out / "supplementary" / "Calibration_target_plausible_ranges.html"
                self.assertTrue(output.exists())
                before = output.read_bytes()
                with self.assertRaises(ValueError):
                    paper.main([str(summary), f"--target-ranges={ranges}"])
                self.assertEqual(output.read_bytes(), before)
                bound = pd.read_csv(points)
                bound.loc[0, "central_value"] = 11.0
                bound.to_csv(points, index=False)
                with self.assertRaisesRegex(ValueError, "central value differs"):
                    paper.main([str(summary), "--target-ranges", str(ranges), "--point-targets", str(points)])
                self.assertEqual(output.read_bytes(), before)
                paper.main([str(summary)])
                self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
