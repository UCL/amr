"""The V3 summary must identify one complete, immutable reference set."""

import hashlib
import json
import shutil
import subprocess
import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd

from . import calibration_summary as summary
from . import report_inputs as inputs
from .calibration_target_ranges import load_reference_ranges


class ReportInputTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.data = self.root / inputs.DATA_DIR
        self.data.mkdir(parents=True)
        source = inputs.REPO_ROOT / inputs.DATA_DIR
        self.manifest = json.loads((source / inputs.MANIFEST).read_bytes())
        self.names = [inputs.MANIFEST, *self.manifest["files"]]
        for name in self.names:
            shutil.copyfile(source / name, self.data / name)

    def test_definition_covers_all_resolved_paths_and_literal_bytes(self):
        targets = summary.CalibrationTargets.load(self.root)
        self.assertEqual(targets.references.definition, "amr.v3.summary.v2")
        tables = {
            targets.resistance_target_path,
            targets.microbiome_resident_path,
            targets.infection_incidence_path,
            targets.microbiome_carriage_path,
            targets.deaths_by_bacteria_path,
            targets.drug_class_targets["path"],
            targets.drug_class_targets["history"]["share_path"],
        }
        self.assertEqual(len(tables), 7)
        self.assertEqual(
            tables | {self.data / name for name in (
                "calibration_targets.json", "resistance_target_sources_v2.csv",
                "calibration_target_ranges_v1.csv", "calibration_target_ranges_v1.schema.json",
            )},
            {self.data / name for name in self.manifest["files"]},
        )
        for path in tables:
            with self.subTest(path=path.name):
                pd.testing.assert_frame_equal(
                    summary._reference_frame(path, targets.references),
                    pd.read_csv(path),
                )
        self.assertEqual(
            targets.references.targets,
            json.loads((self.data / "calibration_targets.json").read_bytes()),
        )

    def test_final_v1_points_and_resistance_decisions(self):
        original = inputs.REPO_ROOT / "data"
        self.assertEqual(self.manifest["source_commit"], "c437b6721039a0a21d61745ce94d68e81a767003")
        for name in self.manifest["files"]:
            with self.subTest(name=name):
                self.assertEqual((self.data / name).read_bytes(),
                                 (original / name).read_bytes().replace(b"\r\n", b"\n"))
        targets = summary.CalibrationTargets.load(self.root)
        self.assertEqual([m["target"] for m in targets.headline_metrics], [7.7, 100, 20, 70])
        self.assertEqual(len(load_reference_ranges(targets.references)), 158)
        reviewed = pd.read_csv(original / "resistance_targets_v2.csv")
        prevalence, severity = summary._load_resistance_targets(targets)
        for actual, component, count in (
            (prevalence, "resistance_prevalence_any_r_positive", 1161),
            (severity, "resistance_severity_conditional_mean_any_r", 1043),
        ):
            expected = reviewed.loc[reviewed.component == component].rename(
                columns={"bacteria": "Bacteria", "value": "target"})
            fields = ["Bacteria", "drug", "target", "include_in_score", "source_id", "score_exclusion_reason"]
            pd.testing.assert_frame_equal(actual[fields], expected[fields])
            self.assertEqual(actual.include_in_score.sum(), count)

    def test_earlier_wide_definition_is_preserved(self):
        directory = inputs.REPO_ROOT / inputs.DATA_DIR / "wide_v1"
        data = (directory / "v3_summary_references_v1.json").read_bytes()
        self.assertEqual(hashlib.sha256(data).hexdigest(),
                         "2f911379251ba5fa5a783fe5bbe6609ac5dd82db93719dd297f713583ee4d85a")
        for name, record in json.loads(data)["files"].items():
            self.assertEqual(hashlib.sha256((directory / name).read_bytes()).hexdigest(), record["sha256"])

    def test_excluded_mortality_does_not_remove_incidence_or_carriage(self):
        targets = summary.CalibrationTargets.load(self.root)
        burden = pd.DataFrame({
            "Bacteria": ["Escherichia coli", "Helicobacter pylori", "MDR Mycobacterium tuberculosis"],
            "Infection target (%)": [1, 1, 1], "Infection simulation (%)": [1, 1, 1],
            "Carriage target (%)": [1, 1, 1], "Carriage simulation (%)": [1, 1, 1],
            "Deaths target (millions)": [1, 1, 1], "Deaths simulation (millions)": [1, 30, 40],
        })
        empty = pd.DataFrame()
        result = summary._calculate_calibration_score(targets, empty, empty, empty, empty, burden, {})
        block = result["block_rows"].set_index("Block").loc["Bacteria burden consistency"]
        self.assertEqual(block["Targets"], 7)
        self.assertEqual(block["Score"], 0)

    def test_any_omission_or_same_size_edit_stops_before_work_and_preserves_results(self):
        previous = self.root / "calibration_summary_123456.txt"
        previous.write_bytes(b"prior report")
        config = summary.PlotConfig(
            output_dir=self.root, simulation_csv=self.root / "simulation_summary_123456.csv"
        )
        with patch.object(summary, "REPO_ROOT", self.root), patch.object(summary, "DataCache") as cache:
            for name in self.names:
                path = self.data / name
                content = path.read_bytes()
                with self.subTest(missing=name):
                    path.unlink()
                    with self.assertRaisesRegex(inputs.ReportInputError, name):
                        summary.generate_calibration_summary(config)
                with self.subTest(changed=name):
                    path.write_bytes(bytes([content[0] ^ 1]) + content[1:])
                    with self.assertRaisesRegex(inputs.ReportInputError, name):
                        summary.generate_calibration_summary(config)
                path.write_bytes(content)
            cache.assert_not_called()
        self.assertEqual(previous.read_bytes(), b"prior report")

    def test_rewriting_manifest_to_match_a_substitution_cannot_redefine_report(self):
        name = "deaths_by_bacteria.csv"
        changed = b"replacement"
        (self.data / name).write_bytes(changed)
        self.manifest["files"][name] = {
            "bytes": len(changed), "sha256": hashlib.sha256(changed).hexdigest()
        }
        (self.data / inputs.MANIFEST).write_text(json.dumps(self.manifest), encoding="utf-8")
        with self.assertRaisesRegex(inputs.ReportInputError, inputs.MANIFEST):
            inputs.load_report_inputs(self.root)

    def test_verified_tables_are_reusable_without_reopening_the_source(self):
        targets = summary.CalibrationTargets.load(self.root)
        path = targets.resistance_target_path
        expected = pd.read_csv(path)
        path.write_bytes(b"replaced after preflight")
        for _ in range(2):
            pd.testing.assert_frame_equal(summary._reference_frame(path, targets.references), expected)
        with self.assertRaisesRegex(inputs.ReportInputError, path.name):
            summary.CalibrationTargets.load(self.root)

    def test_paths_cannot_select_another_reference_set(self):
        snapshot = inputs.load_report_inputs(self.root)
        name = "resistance_targets_v2.csv"
        for value in (name, f"data/../data/{name}", f"data/other/{name}", f"/data/{name}",
                      f"data\\{name}", "data/unlisted.csv"):
            with self.subTest(value=value), self.assertRaises(inputs.ReportInputError):
                snapshot.path(value)
        with self.assertRaises(inputs.ReportInputError):
            summary._reference_frame(self.root / name, snapshot)

    def test_identical_symlink_target_is_still_outside_the_reference_set(self):
        path = self.data / "calibration_targets.json"
        elsewhere = path.rename(self.root / path.name)
        try:
            path.symlink_to(elsewhere)
        except OSError as error:
            self.skipTest(f"Symlinks unavailable on this platform ({error})")
        with self.assertRaisesRegex(inputs.ReportInputError, path.name):
            inputs.load_report_inputs(self.root)

    def test_legacy_optional_matrix_cannot_change_the_report_definition(self):
        name = "potency_audit_matrix.csv"
        (self.data / name).write_bytes(b"extra input")
        with self.assertRaisesRegex(inputs.ReportInputError, name):
            summary.CalibrationTargets.load(self.root)

    def test_standalone_failure_names_invalid_reference(self):
        name = "calibration_targets.json"
        (self.data / name).unlink()
        error = StringIO()
        with patch.object(summary, "REPO_ROOT", self.root), redirect_stderr(error):
            self.assertEqual(summary.main(["--simulation-csv", "run.csv"]), 1)
        self.assertIn(name, error.getvalue())


class SnapshotCommandTests(unittest.TestCase):
    def test_direct_script_outside_checkout_reports_missing_input_without_output(self):
        with TemporaryDirectory() as directory:
            result = subprocess.run(
                [sys.executable, summary.__file__, "--simulation-csv", "absent.csv",
                 "--output-dir", "reports"],
                cwd=directory, capture_output=True, text=True, timeout=60,
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn("absent.csv", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse((Path(directory) / "reports").exists())

    def test_standalone_commands_require_explicit_input(self):
        from . import amr_analysis

        with TemporaryDirectory() as directory:
            for command in (amr_analysis.main, summary.main):
                with self.subTest(command=command.__module__):
                    output = Path(directory) / "reports"
                    with redirect_stderr(StringIO()) as error, self.assertRaises(SystemExit) as stopped:
                        command(["--output-dir", str(output)])
                    self.assertEqual(stopped.exception.code, 2)
                    self.assertIn("--simulation-csv", error.getvalue())
                    self.assertFalse(output.exists())

    def test_default_output_is_checkout_relative_without_changing_directory(self):
        cwd = Path.cwd()
        with TemporaryDirectory() as directory:
            report = Path(directory) / "calibration_summary_123456.txt"
            report.write_text("snapshot", encoding="utf-8")
            output = StringIO()
            with (
                patch.object(summary, "generate_calibration_summary", return_value=report) as generate,
                redirect_stdout(output),
            ):
                self.assertEqual(summary.main(["--simulation-csv", "run.csv"]), 0)
            config = generate.call_args.args[0]
            self.assertEqual(config.simulation_csv, Path("run.csv"))
            self.assertEqual(config.output_dir, inputs.REPO_ROOT / summary.PlotConfig().output_dir)
            self.assertIn(str(report), output.getvalue())
            self.assertEqual(Path.cwd(), cwd)

    def test_absent_result_and_invalid_input_fail_without_success_message(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "empty.txt"
            path.touch()
            results = [None, path, path.with_name("missing.txt"), summary.CalibrationWindowError("invalid window")]
            for result in results:
                with (
                    self.subTest(result=result),
                    patch.object(summary, "generate_calibration_summary", side_effect=[result]) as generate,
                    redirect_stdout(StringIO()) as output,
                    redirect_stderr(StringIO()) as error,
                ):
                    command = ["--simulation-csv", "run.csv", "--output-dir", "results"]
                    self.assertEqual(summary.main(command), 1)
                    self.assertFalse(output.getvalue())
                    self.assertIn("run.csv", error.getvalue())
                    self.assertEqual(generate.call_args.args[0].output_dir, Path("results"))


if __name__ == "__main__":
    unittest.main()
